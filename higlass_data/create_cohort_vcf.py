import contextlib
import gzip
import itertools
import os
import re
import subprocess
import uuid
from dataclasses import dataclass

import click
import numpy as np
import pandas as pd
import negspy.coordinates as nc
from higlass_data.utils import does_tool_exist, get_chroms, get_vcf_header

TILE_SIZE = 1024  # Higlass tile size for 1D tracks
MAX_ZOOM_LEVEL = 23
CONSEQUENCE_LEVELS = ["HIGH", "LOW", "MODERATE", "MODIFIER"]
CONSEQUENCE_COLUMN = "level_most_severe_consequence"
# Variants on these chromosomes take part in the tiling but are not written to the output
EXCLUDED_CHROMS = {"chrM"}
# INFO values that are treated as missing. Missing importance values are ranked as 0.
MISSING_VALUES = {"", ".", "NA"}
WRITE_BATCH_SIZE = 100_000
BGZIP_THREADS = 6


@dataclass
class VariantTable:
    chroms: list  # CHROM of each variant, indexed by id
    bodies: list  # Output line without the CHROM column: "POS\tID\tREF...\n", indexed by id
    frame: pd.DataFrame  # id, absPos, consequence, importance
    excluded: np.ndarray  # True for variants that are not written to the output

    def __len__(self):
        return len(self.bodies)


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def split_header(lines):
    """Consume the header lines of a VCF and return them together with an iterator over the records."""
    header = []
    for line in lines:
        if line.isspace():
            continue
        if not line.startswith("#"):
            records = itertools.chain([line], lines)
            return header, (l for l in records if not l.isspace())
        header.append(line)
    return header, iter(())


def info_regex(key):
    return re.compile(r"(?:^|;)" + re.escape(key) + r"=([^;]*)")


def first_info_value(regex, info, key, chrom, pos):
    match = regex.search(info)
    if match is None:
        raise KeyError(f"INFO field '{key}' is missing for variant {chrom}:{pos}")
    # Multiple values are comma separated, we use the first one
    return match.group(1).split(",", 1)[0]


def parse_variants(lines, importance_column, chrom_info):
    """Parse VCF record lines into the data needed for tiling and writing. Ids are assigned in input order."""
    chroms = []
    bodies = []
    abs_pos = []
    importance = []
    consequence = []
    importance_re = info_regex(importance_column)
    consequence_re = info_regex(CONSEQUENCE_COLUMN)
    chrom_offsets = chrom_info.cum_chrom_lengths

    for id, line in enumerate(lines):
        chrom, pos, _, tail = line.rstrip("\r\n").split("\t", 3)
        info = tail.split("\t", 5)[4]  # REF ALT QUAL FILTER INFO [FORMAT samples]

        importance_value = first_info_value(
            importance_re, info, importance_column, chrom, pos
        )
        if importance_value in MISSING_VALUES:
            importance_value = 0.0
        conseq = first_info_value(consequence_re, info, CONSEQUENCE_COLUMN, chrom, pos)
        if conseq not in CONSEQUENCE_LEVELS:
            print(f"Warning: Consequence level {conseq} not expected.")

        chroms.append(chrom)
        bodies.append(f"{pos}\t{id}\t{tail}\n")
        abs_pos.append(chrom_offsets[chrom] + int(pos))
        importance.append(float(importance_value))
        consequence.append(conseq)

    frame = pd.DataFrame(
        {
            "id": np.arange(len(bodies), dtype=np.int64),
            "absPos": np.array(abs_pos, dtype=np.int64),
            "consequence": consequence,
            "importance": np.array(importance, dtype=np.float64),
        }
    )
    excluded = np.array([c in EXCLUDED_CHROMS for c in chroms], dtype=bool)
    return VariantTable(chroms, bodies, frame, excluded)


def select_multires(frame, max_variants_per_tile, quiet):
    """
    Yield (zoom_level, ids) for every zoom level. Zoom level 0 contains all variants. On zoom level z > 0
    the genome is split into tiles of size TILE_SIZE * 2^z. If a tile contains at least max_variants_per_tile
    variants, only the max_variants_per_tile most important variants per consequence level are kept (ties are
    broken by id) and variants with an unexpected consequence level are dropped. Ids are ordered by tile, then id.
    """
    yield 0, frame["id"].to_numpy()

    ranked = frame.sort_values(
        ["importance", "id"], ascending=[False, True], kind="stable"
    )
    ids = ranked["id"].to_numpy()
    abs_pos = ranked["absPos"].to_numpy()
    consequence_codes, consequence_uniques = pd.factorize(ranked["consequence"])
    is_known_consequence = np.isin(
        consequence_uniques.to_numpy(dtype=object), CONSEQUENCE_LEVELS
    )[consequence_codes]
    num_consequences = max(len(consequence_uniques), 1)

    for zoom_level in range(1, MAX_ZOOM_LEVEL):
        tile = abs_pos // (TILE_SIZE * 2**zoom_level)
        tile_consequence = tile * num_consequences + consequence_codes
        # Position of each variant within its (tile, consequence) group, in order of importance
        rank = (
            pd.Series(tile_consequence)
            .groupby(tile_consequence, sort=False)
            .cumcount()
            .to_numpy()
        )
        _, tile_inverse, tile_counts = np.unique(
            tile, return_inverse=True, return_counts=True
        )
        is_tile_full = tile_counts[tile_inverse] >= max_variants_per_tile
        keep = (rank < max_variants_per_tile) & (is_known_consequence | ~is_tile_full)

        kept_ids = ids[keep]
        kept_ids = kept_ids[np.lexsort((kept_ids, tile[keep]))]
        if not quiet:
            print(
                f"  Zoom level {zoom_level}: kept {len(kept_ids)} variants, removed {len(ids) - len(kept_ids)}"
            )
        yield zoom_level, kept_ids


def write_multires(out, table, max_variants_per_tile, quiet):
    for zoom_level, ids in select_multires(
        table.frame, max_variants_per_tile, quiet
    ):
        ids = ids[~table.excluded[ids]].tolist()
        suffix = f"_{zoom_level}\t"
        chroms, bodies = table.chroms, table.bodies
        for start in range(0, len(ids), WRITE_BATCH_SIZE):
            out.write(
                "".join(
                    chroms[i] + suffix + bodies[i]
                    for i in ids[start : start + WRITE_BATCH_SIZE]
                )
            )


def process_variants(lines, out, importance_column, max_variants_per_tile, chrom_info, quiet):
    table = parse_variants(lines, importance_column, chrom_info)
    if not quiet:
        print(f"Loaded {len(table)} variants")
    if len(table) == 0:
        return
    write_multires(out, table, max_variants_per_tile, quiet)


@contextlib.contextmanager
def bgzip_writer(path):
    """
    Text stream that is bgzip compressed into path. The data goes to a temporary file next to path, which only
    replaces path once compression has succeeded. So path is left untouched if anything fails, and it may also
    be the input file.
    """
    directory, name = os.path.split(os.path.abspath(path))
    tmp_path = os.path.join(directory, f".{name}.{uuid.uuid4().hex}.tmp")
    try:
        with open(tmp_path, "xb") as output:
            proc = subprocess.Popen(
                ["bgzip", "--threads", str(BGZIP_THREADS), "-c"],
                stdin=subprocess.PIPE,
                stdout=output,
                encoding="utf-8",
            )
            try:
                yield proc.stdin
                proc.stdin.close()
            except BaseException:
                proc.kill()
                raise
            finally:
                return_code = proc.wait()
        if return_code != 0:
            raise Exception("Compression failed.")
        os.replace(tmp_path, path)
    except BaseException:
        with contextlib.suppress(FileNotFoundError):
            os.remove(tmp_path)
        raise


@click.command()
@click.help_option("--help", "-h")
@click.option("-i", "--input-vcf", required=True, type=str)
@click.option("-o", "--output-vcf", required=True, type=str)
@click.option(
    "-c",
    "--importance-column",
    required=True,
    type=str,
    help="Value in the info field of the VCF that should be sorted by",
)
@click.option(
    "-m", "--max-tile-values-per-consequence", default=50, required=False, type=int
)
@click.option(
    "-w", "--chromosome-wise", default=False, required=False, type=bool
)
@click.option("-t", "--index-output", required=False, default=True, type=bool)
@click.option("-q", "--quiet", required=False, default=True, type=bool)
def create_cohort_vcf(
    input_vcf, output_vcf, importance_column, max_tile_values_per_consequence, chromosome_wise, index_output, quiet
):
    if not does_tool_exist("bgzip"):
        raise Exception("bgzip is not installed.")
    if not does_tool_exist("tabix"):
        raise Exception("tabix is not installed.")

    chrom_info = nc.get_chrominfo("hg38")
    process_args = (importance_column, max_tile_values_per_consequence, chrom_info, quiet)

    with open_text(input_vcf) as vcf_in, bgzip_writer(output_vcf) as out:
        header, records = split_header(vcf_in)

        if chromosome_wise:
            # Tiles are computed per chromosome, so only one chromosome needs to be held in memory
            out.write(get_vcf_header() + "\n")
            chroms_to_process = set(get_chroms())
            seen_chroms = set()
            for chrom, lines in itertools.groupby(
                records, key=lambda line: line.split("\t", 1)[0]
            ):
                if chrom in seen_chroms:
                    raise Exception(
                        f"Records of {chrom} are not contiguous. The input VCF needs to be sorted by chromosome."
                    )
                seen_chroms.add(chrom)
                if chrom not in chroms_to_process:
                    continue
                if not quiet:
                    print(f"Processing {chrom}")
                process_variants(lines, out, *process_args)
        else:
            out.writelines(header)
            process_variants(records, out, *process_args)

    if index_output:
        cmd = f"tabix -p vcf {output_vcf} || exit 1"
        cmd_result = os.system(cmd)
        if cmd_result > 0:
            raise Exception(f"{cmd} failed.")


if __name__ == "__main__":
    """
    Example:
    python create_cohort_vcf.py -i joint_calling_results.vcf -o joint_calling_results.multires.vcf.gz -c regenie_log10p -q False
    """
    create_cohort_vcf()
