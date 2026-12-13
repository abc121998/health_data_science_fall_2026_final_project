import malariagen_data
import pandas as pd
import numpy as np
import xarray as xr
import sgkit as sg
import os
import operator
from functools import reduce
from genomes import Genome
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

    def getDataVars(self,output='list'):
        if output == 'list':
            vars = list(self.data.data_vars.keys())
        elif output == 'tuple':
            vars = self.data.data_vars.items()
        elif output == 'dict':
            vars = self.data.data_vars
        return vars

    def getCoords(self,output='list'):
        pass

    def mergeData(self,dataset_2,on,modify=True):
        dataset_2 = dataset_2.rename(on)
        new_ds = xr.merge([self.data, dataset_2], join="left")
        if modify:
            self.data = new_ds
        else:
            return new_ds

    def saveChunkToFile(self,chunk,file,delim=''):
        with open(file, 'ab') as f:
            np.savetxt(f, chunk.values, fmt='%d',delimiter=delim)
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

    def assignUniqueIDs(self):
        cur_contigs = self.data.attrs['contigs']
        variant_contigs = np.array(cur_contigs)[self.data['variant_contig'].values]
        variant_positions = ":" + self.data['variant_position'].values.astype('str')
        var_position_id = np.char.add(variant_contigs, variant_positions)

        self.data = self.data.assign_coords(
            variant_pos_id=("variants", var_position_id))

    #load snp data
    def loadData(self,file):
        contigs = self.taxon.getContigs()
        if file.endswith(".zarr"):

            self.data = xr.open_dataset(file).chunk({"variants":100_000,"samples": -1, "ploidy": -1})
            if 'genome_snp' in self.data.data_vars:
                self.data = self.data.rename({"genome_snp": "call_genotype"})
            if 'contigs' not in self.data.attrs.keys():
                self.data = self.data.assign_attrs(contigs=contigs)
        else:
            print('Not a valid file extension (currently only .zarr)')
            return
        self.data = self.data.assign_coords(
            variant_contig=("variants", self.data["variant_contig"].values),
            variant_position=("variants", self.data["variant_position"].values)
        )
        self.assignUniqueIDs()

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

        sel_region = genome.sel(variants=reduce(operator.or_, subsets)).assign_attrs(contigs=tuple(regions.keys()))

        return sel_region

    def convertTextToRegionsDict(self,text):
        contigs = self.taxon.getContigs()
        if text == 'all':
            return {}
        text_split = text.split(',')
        cleaned_regions = {}
        for item in text_split:
            if ':' in item:
                contig, pos = item.split(':')
                if contig not in contigs:
                    return
                if '-'  in pos:
                    start_pos,end_pos = pos.split('-')
                    if start_pos > end_pos:
                        return
                    #placeholder for out-of-range of position
                    if contig not in cleaned_regions:
                        cleaned_regions[contig] = []
                    cleaned_regions[contig].append((start_pos,end_pos))
                else:
                    return
                if contig not in contigs:
                    return
            else:
                cleaned_regions[contig] = []
        return cleaned_regions

    def pruneSNPs(self,regions='all',window_size=500):
        if regions == 'all':
            snps = self.data

        else:
            snps = self.getSNPsInRegion(regions)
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

    def countAltAlleles(self,subset=None,converNA=9):
        if subset is None:
            sum_variants = self.data.sum(dim='ploidy').where(~(self.data < 0).any('ploidy'),converNA).astype(np.int8)
        else:
            sum_variants = subset.sum(dim='ploidy').where(~(subset < 0).any('ploidy'), converNA).astype(np.int8)
        return sum_variants

    def dropInvariantSites(self,subset=None):
        #  sum_2L_subset_variants = countAltAlleles(contig_2L_subset)
        # print('test')
        # contig_2L_subset_geno['variant_pos_id'].to_dataframe()
        if subset is None:
            sum_variants = self.countAltAlleles()
        else:
            sum_variants =  self.countAltAlleles(subset=subset)
        call_genotype = sum_variants['call_genotype'].compute()
        valid_calls = call_genotype.where(call_genotype >= 0)

        # 2. A site is variant if the min valid allele != max valid allele
        is_variant = valid_calls.min(dim=["samples"]) != valid_calls.max(
            dim=["samples"]
        )

        # 3. Filter the DataArray (or the entire Dataset)
        filtered_gt = call_genotype.sel(variants=is_variant)
        return filtered_gt

    def createNJTree(self):
        genotypes = self.data['call_genotype']
        alt_allele_per_cell = allel.GenotypeArray(genotypes).to_n_alt()
        pw_distances = allel.pairwise_distance(alt_allele_per_cell, metric='cityblock')
        #ids=genotypes['sample_id'].values)
        skbio_distances = DistanceMatrix(pw_distances)

        tree = nj(skbio_distances)
        #print(tree.ascii_art())
        return tree

    #export to geno text file
    def convertToGeno(self,file,filtered_snp: xr.Dataset | None=None,convertNA=9,impute=False):

        self.clearOutputFile(file)
        with open(output_dir+file,'w') as f:
            pass
        if filtered_snp:
            snp_data = filtered_snp
        else:
            snp_data = self.data
        geno = self.countAltAlleles(snp_data,convertNA)['call_genotype']
        geno.map_blocks(lambda x: self.saveChunkToFile(x, output_dir+file),template=geno).compute(
            scheduler="single-threaded")


class EnvDataset(Dataset):
    def __init__(self,name):
        self.name = name
        self.type = "Env"

    #load data
    def loadData(self,file,index="sample_id"):
        if file.endswith(".csv"):
            self.data = xr.Dataset.from_dataframe(pd.read_csv(file).set_index(index))

    def getDataAsDatFrame(self,vars):
        return self.data[vars].to_dataframe()

    def convertoEnv(self,file,selected_vars='all'):
        self.clearOutputFile(file)
        if selected_vars == 'all':
            self.data.to_dataframe().to_csv(output_dir+file,index=False,header=False,sep=' ')
        else:
            self.data.to_dataframe()[selected_vars].to_csv(output_dir+file, index=False, header=False, sep=' ')


class SampleDataset(Dataset):
    def __init__(self,name):
        self.name = name
        self.type = "Sample"

    #load sample
    def loadData(self,file,index="sample_id"):
        if file.endswith(".csv"):
            self.data = xr.Dataset.from_dataframe(pd.read_csv(file).set_index(index))