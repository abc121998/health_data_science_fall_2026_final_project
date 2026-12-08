import malariagen_data
import pandas as pd
import numpy as np
import xarray as xr
import sgkit as sg
import os
import operator
from functools import reduce
from genomes import Genome
from calculations import calculatePCA
import allel
from skbio import DistanceMatrix
from skbio.tree import nj

output_dir = 'Output/'
class Dataset:

    def __init__(self):
        self.name = None
        self.type = None
        self.data = xr.Dataset()

    def getName(self):
        return self.name
    def getType(self):
        return self.type
    def getData(self):
        return self.data

    def setData(self,new_data):
        self.data = new_data

    def viewData(self):
        print(self.data)

    def mergeData(self,datast_2,on):
        pass

    def saveChunkToFile(self,chunk,file,overwrite=False):
        with open(file, 'ab') as f:
            np.savetxt(file, chunk.values, fmt='%d',delimiter='')
            return chunk

    def clearOutputFile(self,file):
        if file in os.listdir(output_dir):
            os.remove(output_dir+file)

class SNPDataset(Dataset):
    def __init__(self,name,taxon:Genome,data=xr.Dataset()):
        self.name = name
        self.type = "SNP"
        self.taxon = taxon
        self.data = data

    #load snp data
    def loadData(self,file):
        contigs = self.taxon.getContigs()
        if file.endswith(".zarr"):
            self.data = xr.open_dataset(file).chunk({"variants":100_000,"samples": -1, "ploidy": -1})
            if 'genome_snp' in self.data.data_vars:
                self.data = self.data.rename({"genome_snp": "call_genotype"})
            if 'contigs' not in self.data.attrs.keys():
                self.data = self.data.assign_attrs(contigs=contigs)

        self.data = self.data.assign_coords(
            variant_contig=("variants", self.data["variant_contig"].values),
            variant_position=("variants", self.data["variant_position"].values)
        )

    def getSNPsInRegion(self, regions):
        genome = self.data
        contigs = self.taxon.getContigs()

        contig_to_index = {contigs[i]: i for i in range(0, len(contigs))}

        # regions should be in the format {contig:[(start_pos,end_position)]}
        if type(regions) != dict:
            print('Invalid regions format (should be a dictionary)')
            return

        subsets = []
        for contig in regions:
            if type(regions[contig]) != list:
                print('Invalid regions format (each val in regions dictionary should be a list)')
                return

            if len(regions[contig]) == 0:
                #print('Whole contig')
                subsets.append((genome['variant_contig'] == contig_to_index[contig]))

            for region in regions[contig]:

                if type(region) != tuple:
                    print('Invalid regions format (region list should be comprised of tuples)')
                    return

                if region[0] > region[1]:
                    print('Invalid regions format (end pos > start pos)')
                    print(regions[contig])
                    return

                subsets.append((genome['variant_contig'] == contig_to_index[contig]) & (
                            genome['variant_position'] >= region[0]) & (genome["variant_position"] <= region[1]))

        sel_region = genome.sel(variants=reduce(operator.or_, subsets))

        return sel_region

    def pruneSNPs(self,regions='all',window_size=500):
        if regions == 'all':
            snps = self.data

        else:
            snps = self.getSNPsInRegion(regions).assign_attrs(contigs=tuple(regions.keys()))
            contig_remap = {k:v for v,k in enumerate(np.unique(snps['variant_contig'].values))}
            snps = snps.assign_coords(variant_contig=snps['variant_contig'].to_series().replace(contig_remap).values)
        if not snps:
            print('Unable to prune (unable to select regions)')
            return

        snps = snps.chunk({"variants": 100_000, "samples": -1, "ploidy": -1})
        snps = snps.assign_coords(
            variant_contig=("variants", snps["variant_contig"].values),
            variant_position=("variants", snps["variant_position"].values)
        )

        windowed_snp = sg.window_by_position(snps, size=window_size)
        dosage = snps["call_genotype"].sum(dim="ploidy").astype("float32")
        windowed_snp["call_dosage"] = dosage.where(dosage >= 0, np.nan)

        pruned_snps = sg.ld_prune(windowed_snp)
        return pruned_snps

    def getPCABySNP(self,regions='default'):
        if regions == 'all':
            pruned_snps = self.pruneSNPs(regions='all')
        elif regions == 'default':
            pre_selected_regions = self.taxon.getRegions()
            pruned_snps = self.pruneSNPs(pre_selected_regions)
        else:
            pruned_snps = self.pruneSNPs(regions)

        pca = calculatePCA(pruned_snps)
        return pca

    def createNJTree(self):
        genotypes = self.data['call_genotype']
        alt_allele_per_cell = allel.GenotypeArray(genotypes).to_n_alt()
        pw_distances = allel.pairwise_distance(alt_allele_per_cell, metric='cityblock')
        skbio_distances = DistanceMatrix(pw_distances)

        tree = nj(skbio_distances)
        print(tree.ascii_art())
        return tree

    #export to geno text file
    def convertToGeno(self,file,filtered_snp: xr.Dataset() | None=None):
        self.clearOutputFile(file)
        with open(output_dir+file,'w') as f:
            pass
        if filtered_snp:
            snp_data = self.data
        else:
            snp_data = filtered_snp
        geno = snp_data.sum(dim='ploidy').where(~(self.data < 0).any('ploidy'), 9).astype(np.int8)['call_genotype']
        geno.map_blocks(lambda x: self.saveChunkToFile(x, output_dir+file),template=geno).compute(
            scheduler="single-threaded")


class EnvDataset(Dataset):
    def __init__(self,name):
        self.name = name
        self.type = "Env Vars"

    #load data
    def loadData(self,file,index="sample_id"):
        if file.endswith(".csv"):
            self.data = xr.Dataset.from_dataframe(pd.read_csv(file).set_index(index))


    def convertoEnv(self,file,selected_vars='all'):
        self.clearOutputFile(file)
        if selected_vars != 'all':
            self.data.to_dataframe().to_csv(file,index=False,header=False,sep=' ')
        else:
            self.data.to_dataframe()[selected_vars].to_csv(file, index=False, header=False, sep=' ')

class SampleDataset(Dataset):
    def __init__(self,name):
        self.name = name
        self.type = "Sample"

    #load sample
    def loadData(self,file,index="sample_id"):
        if file.endswith(".csv"):
            self.data = xr.Dataset.from_dataframe(pd.read_csv(file).set_index(index))