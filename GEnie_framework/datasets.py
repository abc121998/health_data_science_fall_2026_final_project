import pandas as pd
import numpy as np
import allel
from skbio import DistanceMatrix
from skbio.tree import nj
import scipy.stats as stats
import xarray as xr
from functools import reduce
import os
import operator
import sgkit as sg
from GEnie_framework.config import OUTPUT_FOLDER
from GEnie_framework.genomes import Genome

output_folder = str(OUTPUT_FOLDER) + "/"
class Dataset:

    """Base class for managing xarray-backed biological and environmental datasets."""
    def __init__(self):
        self.name = None
        self.type = None
        self.data = xr.Dataset()

    def getName(self):
        """Return the dataset's display name.

              :return: Dataset name.
              :rtype: str
              """
        return self.name

    def getType(self):
        """Return the dataset type (e.g., 'SNP', 'Env', or 'Sample').

             :return: Dataset category.
             :rtype: str
             """
        return self.type

    def getData(self):
        """Return the underlying xarray.Dataset object.

                :return: Stored dataset.
                :rtype: xr.Dataset
                """
        return self.data

    def setData(self,new_data):
        """Replace the underlying xarray.Dataset with new data.

               :param new_data: New xarray dataset to store.
               :type new_data: xr.Dataset
               """
        self.data = new_data

    def getDataVars(self,output='list'):
        """Retrieve the data variables stored in the dataset.

          :param output: Return format ('list', 'tuple', or 'dict').
          :type output: str
          :return: Data variable names or items in the requested format.
          :rtype: list or ItemsView or DataVariables
          """
        if output == 'list':
            vars = list(self.data.data_vars.keys())
        elif output == 'tuple':
            vars = self.data.data_vars.items()
        elif output == 'dict':
            vars = self.data.data_vars
        return vars

    def mergeData(self,dataset_2,on,modify=True):
        """Left-join another xarray DataArray or Dataset onto this dataset.

        :param dataset_2: Secondary xarray object to merge.
        :type dataset_2: xr.DataArray or xr.Dataset
        :param on: Dictionary mapping dimension names for alignment.
        :type on: dict
        :param modify: If True, updates ``self.data`` in place; otherwise returns merged dataset.
        :type modify: bool
        :return: Merged dataset if ``modify`` is False, otherwise None.
        :rtype: xr.Dataset or None
        """
        dataset_2 = dataset_2.rename(on)
        new_ds = xr.merge([self.data, dataset_2], join="left")
        if modify:
            self.data = new_ds
        else:
            return new_ds

    def saveChunkToFile(self,chunk,file,delim=''):
        """Append a Dask array block as integer text rows to an output file.

                :param chunk: xarray DataArray block to write.
                :type chunk: xr.DataArray
                :param file: Destination file path.
                :type file: str
                :param delim: Column delimiter string (default '' for .geno format).
                :type delim: str
                :return: Unmodified chunk (required by ``xarray.map_blocks``).
                :rtype: xr.DataArray
                """

        with open(file, 'ab') as f:
            np.savetxt(f, chunk.values, fmt='%d',delimiter=delim)
            return chunk

    def clearOutputFile(self,file):
        """Delete an existing file from the output directory if present.

                :param file: Filename inside ``OUTPUT_FOLDER`` to remove.
                :type file: str
                """
        if file in os.listdir(output_folder):
            os.remove(output_folder+file)

class SNPDataset(Dataset):

    def __init__(self,name,taxon:Genome,data=xr.Dataset()):
        """Handles genomic SNP datasets, region filtering, LD pruning, imputation, and .geno export."""
        self.name = name
        self.type = "SNP"
        self.taxon = taxon
        self.data = data

    def assignUniqueIDs(self):
        """Create 'contig:position' string coordinates (``variant_pos_id``) for all variants."""
        cur_contigs = self.data.attrs['contigs']
        variant_contigs = np.array(cur_contigs)[self.data['variant_contig'].values]
        variant_positions = ":" + self.data['variant_position'].values.astype('str')
        var_position_id = np.char.add(variant_contigs, variant_positions)

        self.data = self.data.assign_coords(
            variant_pos_id=("variants", var_position_id))

    #load snp data
    def loadData(self,file):
        """Load biallelic SNP genotype calls from a .zarr store into a chunked xarray.Dataset.

               :param file: Path to the input .zarr directory.
               :type file: str
               """
        contigs = self.taxon.getContigs()
        if file.endswith(".zarr"):
            # Chunk along variants so large whole-genome datasets fit in memory via Dask
            self.data = xr.open_dataset(file).chunk({"variants":100_000,"samples": -1, "ploidy": -1})
            if 'genome_snp' in self.data.data_vars:
                self.data = self.data.rename({"genome_snp": "call_genotype"})
            if 'contigs' not in self.data.attrs.keys():
                self.data = self.data.assign_attrs(contigs=contigs)
        else:
            print('Not a valid file extension (currently only .zarr)')
            return

        # Promote contig and position to explicit coordinates required by sgkit windowing
        self.data = self.data.assign_coords(
            variant_contig=("variants", self.data["variant_contig"].values),
            variant_position=("variants", self.data["variant_position"].values)
        )
        self.assignUniqueIDs()

    def getSNPsInRegion(self, regions):
        """Subset variants falling within specified contigs or base-pair coordinate ranges.

           :param regions: Dictionary mapping contig names to lists of ``(start, end)`` tuples,
               or empty lists to select an entire contig (e.g., ``{'3L': [(15000000, 41000000)]}``).
           :type regions: dict
           :return: Subsetted dataset containing only variants in the requested regions.
           :rtype: xr.Dataset
           """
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
        """Parse a user-entered region string into a structured region dictionary.

                :param text: Semicolon-separated region string (e.g., ``'3L:15000000-41000000;2L'``) or ``'all'``.
                :type text: str
                :return: Dictionary mapping contigs to ``(start, end)`` ranges, or None if invalid.
                :rtype: dict or None
                """
        contigs = self.taxon.getContigs()
        #if genome-wide don't return empty dict (no filtering)
        if text == 'all':
            return {}

        text_split = text.split(';')
        #end early if no text
        if len(text_split)==0:
            return
        cleaned_regions = {}
        for item in text_split:
            print(item)
            #if the region string is a partial contig, split into contig and position range
            if ':' in item:
                contig, pos = item.split(':')
                #if at any point a contig is not a valid one for the genome, stop conversion early
                if contig not in contigs:
                    return
                #if a position range is expected, the start and end positions must be split by a -
                if '-'  in pos:
                    start_pos,end_pos = [int(p.replace(',','')) for p in pos.split('-')]
                    #end early if the start pos is larger than the end pos
                    if start_pos > end_pos:
                        return
                    #placeholder for out-of-range of position
                    #add partial region to the respective contig
                    if contig not in cleaned_regions:
                        cleaned_regions[contig] = []
                    cleaned_regions[contig].append((start_pos,end_pos))
                #end early if not
                else:
                    return

                if contig not in contigs:
                    return
            # if it's a full contig
            else:
               #ends conversion if any contig isn't valid
                if item not in contigs:
                    return
                cleaned_regions[item] = []
        return cleaned_regions

    def pruneSNPs(self,regions='all',window_size=500):
        """Perform linkage disequilibrium (LD) pruning across the genome or a subregion.

                :param regions: ``'all'`` for genome-wide pruning, or a region dictionary for subset pruning.
                :type regions: str or dict
                :param window_size: Sliding window size in base pairs for LD calculation.
                :type window_size: int
                :return: LD-pruned dataset containing ``call_dosage``.
                :rtype: xr.Dataset
                """
        if regions == 'all':
            snps = self.data

        else:
            snps = self.getSNPsInRegion(regions)
            # sg.window_by_position requires zero-based contiguous contig indices (0..N-1)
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
        # Convert diploid calls to alternate allele dosage (0, 1, 2); mask negative missing calls as NaN
        windowed_snp["call_dosage"] = dosage.where(dosage >= 0, np.nan)

        pruned_snps = sg.ld_prune(windowed_snp)
        return pruned_snps

    def countAltAlleles(self,subset=None,converNA=9):
        """Calculate alternate allele dosage (0, 1, 2) across ploidy, masking negative calls as NaN.

        :param subset: Optional subsetted dataset; defaults to ``self.data``.
        :type subset: xr.Dataset or None
        :param converNA: Missing value placeholder code.
        :type converNA: int
        :return: Dataset with an added ``dosage`` variable.
        :rtype: xr.Dataset
        """
        if subset is None:
            snp = self.data
        else:
            snp = subset

        # sgkit encodes missing alleles as -1; skipna=False ensures half-missing diploid calls become NaN
        sum_variants = snp.assign(dosage=snp['call_genotype'].where(snp['call_genotype'] >= 0).sum(
            dim='ploidy',skipna=False))
        return sum_variants

    def dropInvariantSites(self,sum_variants:xr.Dataset):
        """Remove monomorphic variants where all samples share the same allele dosage.

             :param sum_variants: Dataset containing a ``dosage`` variable.
             :type sum_variants: xr.Dataset
             :return: Filtered dataset containing only polymorphic variants.
             :rtype: xr.Dataset
             """
        if 'call_genotype' not in sum_variants.data_vars:
            print('No call_genotype variable, creating now')
            sum_variants = self.countAltAlleles(sum_variants)


        dosages = sum_variants['dosage'].chunk({'variants': 100_000, 'samples': -1})
        # Monomorphic sites cause division-by-zero / NaN z-scores during LFMM
        is_variant = (dosages.min(dim=["samples"]) != dosages.max(
            dim=["samples"]
        )).compute()

        filtered_gt = sum_variants.sel(variants=is_variant)
        return filtered_gt

    def imputeMissingSNPS(self,subset=None,method='most_frequent'):
        """Impute missing genotype dosages per variant across samples.

             :param subset: Dataset containing ``dosage``.
             :type subset: xr.Dataset
             :param method: Imputation strategy (currently supports ``'most_frequent'``).
             :type method: str
             :return: Dataset with missing dosages filled.
             :rtype: xr.Dataset
             """

        if 'dosage' not in subset.data_vars:
            print('No dosage variable, creating now')
            subset = self.countAltAlleles(subset)
        if method == 'most_frequent':
            # Remove variants where every single sample is missing (mode would be undefined)
            subset = subset.dropna(dim='variants', how='all', subset=['dosage'])
            imputed_variants = xr.apply_ufunc(lambda x: stats.mode(x,axis=-1,nan_policy="omit", keepdims=False).mode,
                                              subset['dosage'],input_core_dims=[['samples']],dask="parallelized",output_dtypes=[int])

            subset = subset.assign(dosage=subset['dosage'].fillna(imputed_variants))

        return subset

    def preprocessLFMMdata(self, subset=None):
        """Run dosage calculation, missing genotype imputation, and invariant site removal.

                :param subset: Optional subsetted dataset; defaults to ``self.data``.
                :type subset: xr.Dataset or None
                :return: Cleaned dataset ready for .geno export and LFMM testing.
                :rtype: xr.Dataset
                """
        sum_variants = self.countAltAlleles(subset=subset)
        print(sum_variants)
        imputed_snps = self.imputeMissingSNPS(sum_variants)
        print(imputed_snps)
        imputed_snps_drop_invariant = self.dropInvariantSites(imputed_snps)
        print(imputed_snps_drop_invariant)
        return imputed_snps_drop_invariant


    def createNJTree(self):
        """Build a Neighbor-Joining phylogenetic tree from pairwise Manhattan genetic distances.

        :return: Neighbor-Joining phylogenetic tree.
        :rtype: skbio.TreeNode
        """

        genotypes = self.data['call_genotype']
        alt_allele_per_cell = allel.GenotypeArray(genotypes).to_n_alt()
        pw_distances = allel.pairwise_distance(alt_allele_per_cell, metric='cityblock')

        skbio_distances = DistanceMatrix(pw_distances)

        tree = nj(skbio_distances)

        return tree


    def convertToGeno(self,file,filtered_snp: xr.Dataset | None=None,convertNA=9,impute=False):
        """Export variant allele dosages to a space-free .geno text file (variants x samples).

               :param file: Output filename within ``OUTPUT_FOLDER``.
               :type file: str
               :param filtered_snp: Optional subsetted dataset to export instead of ``self.data``.
               :type filtered_snp: xr.Dataset or None
               :param convertNA: Integer code used to represent missing genotypes.
               :type convertNA: int
               :param impute: Reserved flag for imputation behavior.
               :type impute: bool
               """
        self.clearOutputFile(file)
        with open(output_folder+file,'w') as f:
            pass
        if filtered_snp is not None:
            snp_data = filtered_snp
        else:
            snp_data = self.data


        if 'dosage' not in snp_data.data_vars:
            print('missing dosage variable, creating now')
            snp_data = self.countAltAlleles(snp_data,convertNA)

        # LEA's .geno format requires integer dosages (0, 1, 2) with 9 representing missing calls
        geno = snp_data['dosage'].fillna(convertNA).where(~(snp_data['dosage'] < 0),convertNA).astype(np.int8)

        # Force single-threaded execution so Dask blocks append sequentially in exact variant order
        geno.map_blocks(lambda x: self.saveChunkToFile(x, output_folder+file),template=geno).compute(
            scheduler="single-threaded")


class EnvDataset(Dataset):
    """Manages sample-level environmental variables and .env file exports."""
    def __init__(self,name):
        self.name = name
        self.type = "Env"


    def loadData(self,file,index="sample_id"):
        """Load environmental measurements from a CSV file indexed by sample ID.

                :param file: Path to the input .csv file.
                :type file: str
                :param index: Column name to use as the sample index.
                :type index: str
                """
        if file.endswith(".csv"):
            self.data = xr.Dataset.from_dataframe(pd.read_csv(file).set_index(index))

    def getDataAsDatFrame(self,vars):
        """Extract selected environmental variables as a pandas DataFrame.

               :param vars: List of environmental variable column names.
               :type vars: list[str]
               :return: DataFrame containing the requested variables.
               :rtype: pd.DataFrame
               """

        return self.data[vars].to_dataframe()

    def convertoEnv(self,file,selected_vars='all'):
        """Export selected environmental variables to a space-delimited .env file without headers.

           :param file: Output filename within ``OUTPUT_FOLDER``.
           :type file: str
           :param selected_vars: ``'all'`` or a list of variable names to export.
           :type selected_vars: str or list[str]
           """
        self.clearOutputFile(file)
        if selected_vars == 'all':
            self.data.to_dataframe().to_csv(output_folder+file,index=False,header=False,sep=' ')
        else:
            self.data.to_dataframe()[selected_vars].to_csv(output_folder+file, index=False, header=False, sep=' ')


class SampleDataset(Dataset):
    """Manages sample metadata tables."""

    def __init__(self,name):
        self.name = name
        self.type = "Sample"

    #load sample
    def loadData(self,file,index="sample_id"):
        """Load sample metadata from a CSV file indexed by sample ID.

               :param file: Path to the input .csv file.
               :type file: str
               :param index: Column name to use as the sample index.
               :type index: str
               """
        if file.endswith(".csv"):
            self.data = xr.Dataset.from_dataframe(pd.read_csv(file).set_index(index))