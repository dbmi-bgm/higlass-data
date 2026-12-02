import click
import numpy as np
import pandas as pd
from granite.lib import vcf_parser
import negspy.coordinates as nc

TILE_SIZE = 1024  # Higlass tile size for 1D tracks
MAX_ZOOM_LEVEL = 23


class Coverage:

    input_filepath = ""
    output_filepath = ""
    chromosomes = []
    variants = []
    variants_multires = []
    variants_df = []
    variants_by_id = {}
    tile_sizes = []
    chrom_info = ""
    quiet = True

    def __init__(
        self,
        input_filepath,
        output_filepath,
        assembly,
        quiet,
    ):
        self.input_filepath = input_filepath
        self.output_filepath = output_filepath
        self.quiet = quiet
        self.variants = self.load_variants()
        self.chromosomes = self.get_chromosomes()
        self.tile_sizes = [TILE_SIZE * (2**i) for i in range(0, MAX_ZOOM_LEVEL)]
        self.chrom_info = nc.get_chrominfo(assembly)

    def load_variants(self):
        if not self.quiet:
            print("Loading variants...")
        variants = []
        vcf_obj = vcf_parser.Vcf(self.input_filepath)
        for record in vcf_obj.parse_variants():
            variants.append({
                "ID": record.ID,
                "CHROM": record.CHROM,
                "POS": record.POS,
            })

        if not self.quiet:
            print("Loading variants complete.")
        return variants

    # Create a matrix of the data that we use for filtering
    def create_variants_dataframe(self):
        chromosomes = []
        ids = []
        pos = []
        absPos = []

        if not self.quiet:
            print("Creating data frame for easy querying during aggregation.")

        for variant in self.variants:

            chromosomes.append(variant["CHROM"])
            ids.append(variant["ID"])
            pos.append(variant["POS"])
            absPos.append(
                nc.chr_pos_to_genome_pos(variant["CHROM"], variant["POS"], self.chrom_info)
            )

        d = {
            "chr": chromosomes,
            "id": ids,
            "pos": pos,
            "absPos": absPos
        }
        self.variants_df = pd.DataFrame(data=d)

    def get_chromosomes(self):
        if not self.quiet:
            print("Extracting chromosomes...")
        chrs = list(set(map(lambda v: v["CHROM"], self.variants)))
        if "chrM" in chrs:
            chrs.remove("chrM")
        chrs.sort()
        if not self.quiet:
            print("Chromosomes used: ", chrs)
        return chrs

    def create_coverage_bed(self):
        self.create_variants_dataframe()

        with open(self.output_filepath, "w") as output:

            for chr in self.chromosomes:
                chr_variants = self.variants_df[self.variants_df.chr == chr]
                pos = chr_variants["pos"].to_numpy()
                # Bins cover [0, last_pos), where last_pos is the position of the chromosome's last record
                num_bins = -(-int(pos[-1]) // TILE_SIZE)
                counts = np.bincount(pos // TILE_SIZE, minlength=num_bins)[:num_bins]
                starts = np.arange(num_bins) * TILE_SIZE
                output.write(
                    "".join(
                        f"{chr}\t{start}\t{start + TILE_SIZE}\t.\t{count}\n"
                        for start, count in zip(starts.tolist(), counts.tolist())
                    )
                )

    

@click.command()
@click.help_option("--help", "-h")
@click.option("-i", "--input-vcf", required=True, type=str)
@click.option("-o", "--output-bed", required=True, type=str)
@click.option("-a", "--assembly", required=True, type=str)
@click.option("-q", "--quiet", required=False, default=True, type=bool)
def create_coverage_bed(
    input_vcf, output_bed, assembly, quiet
):
    input_filepath = input_vcf
    output_bed_filepath = output_bed

    cov = Coverage(
        input_filepath,
        output_bed_filepath,
        assembly,
        quiet,
    )

    cov.create_coverage_bed()


if __name__ == "__main__":
    create_coverage_bed()
