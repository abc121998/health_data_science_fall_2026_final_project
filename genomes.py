import malariagen_data
ag3 = malariagen_data.Ag3()

class Genome:
    def __init__(self, taxon,contigs):
        self.taxon_name = taxon
        self.contigs = contigs
        self.specific_regions = {}

    def getContigs(self):
        return self.contigs

    def getRegions(self):
        return self.specific_regions

    def pubMedLit(self):
        pass



class Mosquito(Genome):
    def __init__(self,taxon = 'Mosquito',
                 regions ={'3L': [(15_000_000, 41_000_000)], '3R': [(1_000_000, 37_000_000)]}):
        self.taxon_name = taxon
        self.contigs = ag3.contigs
        self.selected_regions = regions

    def getAg3FeatureAnnotations(self):
        pass


