import malariagen_data
import pandas as pd
import numpy as np
import xarray as xr
import sgkit as sg
import os
import operator
from functools import reduce
ag3 = malariagen_data.Ag3()
contig_to_index = {ag3.contigs[i]:i for i in range(0,len(ag3.contigs))}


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

    def viewData(self):
        print(self.data)

    def mergeData(self,datast_2,on):
        pass

    def saveChunkToFile(self,chunk,file,overwrite=False):
        with open('output/'+file, 'ab') as f:
            np.savetxt(file, chunk.values, fmt='%d')
            return chunk

class SNPDataset(Dataset):
    def __init__(self,name,taxon='gambiae'):
        self.name = name
        self.type = "SNP"
        self.taxon = taxon

    #load snp data
    def loadData(self,file):
        if file.endswith(".zarr"):
            self.data = xr.open_dataset(file)


    def getSNPsInRegion(self, regions):
        genome = self.data
        # regions should be in the format {contig:[(start_pos,end_position)]}
        if type(regions) != dict:
            print('Invalid regions format (should be a dictionary)')
            return

        subsets = []
        for contig in regions:
            if type(regions[contig]) != list:
                print('Invalid regions format (each val in regions dictionary should be a list)')
                return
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
            snps = self.getSNPsInRegion(self.data, regions)
        if not snps:
            print('Unable to prune (unable to select regions)')
            return

        snps.chunk({"variants": 100_000, "samples": -1, "ploidy": -1}).assign_attrs(contigs=snps.attrs['contigs'])
        snps.assign_coords(
            variant_contig=("variants", snps["variant_contig"].values),
            variant_position=("variants", snps["variant_position"].values)
        )

        windowed_snp = sg.window_by_position(snps, size=window_size)
        dosage = snps["call_genotype"].sum(dim="ploidy").astype("float32")
        windowed_snp["call_dosage"] = dosage.where(dosage >= 0, np.nan)

        pruned_snps = sg.ld_prune(windowed_snp)
        return pruned_snps

    def getPopPCABySNP(self):
        pass

    #export to geno
    def convertToGeno(self,file):
        if file in os.listdir('output'):
            os.remove('output/'+file)

        geno = self.data.sum(dim='ploidy').where(~(self.data < 0).any('ploidy'), 9).astype(np.int8)
        geno.map_blocks(lambda x: self.saveChunkToFile(x, file)).compute(
            scheduler="single-threaded")



class EnvDataset(Dataset):
    def __init__(self,name):
        self.name = name
        self.type = "Env Vars"

    #load data
    def loadData(self,file):
        if file.endswith(".csv"):
            self.data = pd.read_csv(file).to_xarray()

    def convertoEnv(self,file):
        if file in os.listdir('output'):
            os.remove('output/'+file)
        self.data.to_dataframe().to_csv(file,index=False,sep=' ')

class SampleDataset(Dataset):
    def __init__(self,name):
        self.name = name
        self.type = "Sample"

    #load sample