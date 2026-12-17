import malariagen_data
import pandas as pd

# Initialize MalariaGEN Anopheles gambiae 3 (Ag3) resource for reference contigs and GFF features
ag3 = malariagen_data.Ag3()

class Genome:
    """Base class representing a reference organism's genome assembly and regions of interest."""

    def __init__(self, taxon,contigs):
        self.taxon_name = taxon
        self.contigs = contigs
        self.specific_regions = {}

    def getContigs(self):
        """Return the reference contigs for this genome.

              :return: Chromosome/contig identifiers.
              :rtype: list[str] or tuple[str]
              """
        return self.contigs

    def getRegions(self):
        """Return predefined genomic regions of interest.

                :return: Dictionary mapping contig names to coordinate intervals.
                :rtype: dict
                """
        return self.specific_regions

    def pubMedLit(self):
        pass



class Mosquito(Genome):
    def __init__(self,taxon = 'Mosquito',
                 regions ={'3L': [(15_000_000, 41_000_000)], '3R': [(1_000_000, 37_000_000)]}):
        self.taxon_name = taxon
        self.contigs = ag3.contigs
        self.selected_regions = regions
        self.features = ag3.genome_features()

    def getSignificantAnnotations(self,signficant_snps, anno_type='features'):
        """Map candidate SNP coordinates to overlapping GFF gene/exon features or site-level annotations.

                :param signficant_snps: Iterable of ``(contig, position)`` tuples (e.g., ``[('3L', 15000019)]``).
                :type signficant_snps: list[tuple[str, int]]
                :param anno_type: Annotation mode (``'features'`` for GFF intervals or ``'sites'`` for Ag3 site annotations).
                :type anno_type: str
                :return: DataFrame of overlapping genomic annotations tagged with each candidate SNP ID, or None if invalid.
                :rtype: pd.DataFrame or None
                """
        if anno_type == 'features':
            genome_features =  self.features
            overlapping_regions = pd.DataFrame()
            for contig, pos in signficant_snps:
                temp = genome_features[
                    (genome_features['type'] != 'chromosome') & (genome_features['contig'] == contig) &
                    (genome_features['start'] <= pos) & (genome_features['end'] >= pos)]
                temp['Significant SNP'] = contig + ":" + str(pos)
                overlapping_regions = pd.concat([overlapping_regions, temp])
            return overlapping_regions
        elif anno_type == 'sites':
            site_annotations = pd.DataFrame()
            for contig, pos in signficant_snps:
                new_anno = ag3.site_annotations(region=contig + ':' + str(pos))
                site_annotations.append([site_annotations, new_anno])
            return site_annotations
        else:
            print('No known annotation type')
            return

