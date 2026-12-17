from GEnie_framework.actions import userInputValidation,selectVars,addNewDataset
from GEnie_framework.models import PCA,LFMM
from GEnie_framework.reporting import getPCAFigs, renderNJTTree, createManhattanPlot, REPORT_FOLDER
import plotly.express as px
import numpy as np
import pandas as pd
report_folder = str(REPORT_FOLDER) + "/"

class Workflow():

    """Base workflow class for loading SNP and environmental datasets."""
    def __init__(self):
        self.workflow_name = None

    def loadData(self,type='GEA',dataset_files={}):
        """Load SNP and environmental datasets interactively or from a pre-configured dictionary.

                :param type: Analysis workflow type (default ``'GEA'``).
                :type type: str
                :param dataset_files: Optional dict mapping ``'SNP'`` and ``'Env'`` to ``(dataset_name, filename)`` tuples.
                :type dataset_files: dict
                """
        print('Preparing data...')
        if type == 'GEA':
            if 'SNP' in dataset_files.keys():
                snp_ds = addNewDataset('SNP',ds_name=dataset_files['SNP'][0],ds_file=dataset_files['SNP'][1])
            else:
                snp_ds = addNewDataset('SNP')
            if 'Env' in dataset_files.keys():
                env_ds = addNewDataset('Env',ds_name=dataset_files['Env'][0],ds_file=dataset_files['Env'][1])
            else:
                env_ds = addNewDataset('Env')

        self.snp_ds = snp_ds
        self.env_ds = env_ds

class PopulationWorkflow(Workflow):

    """Orchestrates LD pruning, PCA visualization, and Neighbor-Joining tree generation."""
    def __init__(self,snp_ds):
        self.workflow_name = 'Population Structure'
        self.snp_ds = snp_ds

    def colorSamples(self,env_ds,color):
        """Merge a metadata column from an EnvDataset onto the SNPDataset for plot coloring.

               :param env_ds: Environmental dataset containing sample metadata.
               :type env_ds: EnvDataset
               :param color: Column name to merge onto ``SNPDataset``.
               :type color: str
               """
        env_ds = env_ds
        self.snp_ds.mergeData(env_ds.data[color], on={'sample_id': 'samples'})
        self.snp_ds.data[color] = self.snp_ds.data[color].as_numpy()

    def runPopulationAnalysis(self, color_val=None, file_prefix=''):
        """Run interactive region selection, LD pruning, PCA plots, and NJ tree rendering.

                :param color_val: Optional metadata column name used to color samples in plots.
                :type color_val: str or None
                :param file_prefix: Optional prefix for saved report files.
                :type file_prefix: str
                :return: Tuple of ``(pca_pruned_snp, pca_results)``.
                :rtype: tuple[xr.Dataset, tuple]
                """
        print('Starting Population Structure Analysis...')
        options = {'0': 'genome-wide', '1': 'default region', '2': 'custom region(s)'}

        snp_is_filtered = userInputValidation('Do you want the whole genome or a specific region?\n' + '\n'.join(
            [k + '- ' + v for k, v in options.items()])
                                              , options)
        if snp_is_filtered == '0':
            pca_pruned_snp = self.snp_ds.pruneSNPs()
        elif snp_is_filtered == '1':
            pca_pruned_snp = self.snp_ds.pruneSNPs({'3L': [(15_000_000, 41_000_000)]})
        elif snp_is_filtered == '2':
            pca_region_dict = userInputValidation("Enter SNP region(s) of interest   \n "
                                   "(can be an contig name (ex. 2L) or position ranges (ex. {contig_name}:{start_pos}-{end_pos})\n"
                                   "multiple ranges should be seperated by a ;", self.snp_ds)
            pca_pruned_snp = self.snp_ds.pruneSNPs(pca_region_dict)
        else:
            print('Invalid option')
            return
        pca = PCA(pca_pruned_snp)
        pca_results = pca.calculatePCA()

        pca_bar_fig = pca.plotPCA('bar')
        if color_val:
            color_key = (color_val, pca_pruned_snp[color_val])
            pca_scatter_fig = pca.plotPCA('scatter', color=color_key)
        else:
            pca_scatter_fig = pca.plotPCA('scatter')

        getPCAFigs(pca_scatter_fig, pca_bar_fig)
        nj_tree = self.snp_ds.createNJTree()
        data = self.snp_ds.data
        if color_val:
            categories = list(np.unique(data[color_val].values))
            sample_ids = data[['sample_id', 'admin1_name']].to_dataframe().reset_index()
            color_dict = {categories[i]: px.colors.qualitative.Plotly[i] for i in range(len(categories))}
            color_samples = {str(i): color_dict[row['admin1_name']] for i, row in sample_ids.iterrows()}
            renderNJTTree(nj_tree,color_samples=color_samples)
        else:
            renderNJTTree(nj_tree)
        input('Completed Population Structure Analysis...\nPress enter to continue')
        return pca_pruned_snp, pca_results

class GEAWorkflow(Workflow):

    """Orchestrates end-to-end Genotype-Environment Association (LFMM) analysis and annotation."""
    def __init__(self):
        self.workflow_name = 'GEA'

    def runLFMMAnalysis(self, pca_filtered_snp,params={'k':None,'snp_test_filename':None,
                                                       'env_filename':None,'selected_env_vars':None,
                                                       'lfmm_region_option':None,'impute_method':None,}):
        """Configure parameters, preprocess SNP/env files, and execute LFMM modeling.

        :param pca_filtered_snp: LD-pruned dataset used to estimate latent population structure.
        :type pca_filtered_snp: xr.Dataset
        :param params: Dictionary of pre-filled LFMM configuration options; prompts user for any None values.
        :type params: dict
        :return: Tuple of ``(LFMM_model_instance, result_csv_filename)``.
        :rtype: tuple[LFMM, str]
        """
        print('Starting GEA/LFMM Analysis...')
        snp_ds = self.snp_ds
        env_ds = self.env_ds
        region_dict = None
        lfmm_snp = None

        # ... parameter validation & region selection ...
        # ask user to decide on K
        if params['k'] is None:
            k = userInputValidation('Enter the num of ancestoral populations (K):', 'int')
        else:
            k = params['k']

        if params['snp_test_filename'] is None:
            snp_filename = userInputValidation('Enter the desired name for the new geno file of biallelic SNP calls', '.geno')
        else:
            snp_filename = params['snp_test_filename']

        if params['env_filename'] is None:
            env_filename = userInputValidation('Enter the desired name for the new env file', 'env')
        else:
            env_filename = params['env_filename']

        if params['selected_env_vars'] is None:
            all_env_vars = env_ds.getDataVars()
            selected_vars = selectVars(all_env_vars)
        else:
            selected_vars = params['selected_env_vars']

        if params['lfmm_region_option'] is None:
            region_options = {'0': 'Genome-Wide', '1': 'New Region(s)', '2': 'Same as PCA'}
            lfmm_region = userInputValidation(
                'Select the Region(s) For the LFMM Model Testing\n' + '\n'.join([k + '- ' + v for k, v in region_options.items()]),region_options)
        elif type(params['lfmm_region_option']) is dict:
            lfmm_region = '1'
            region_dict = params['lfmm_region_option']
        else:
            lfmm_region = params['lfmm_region_option']

        if params['impute_method'] is None:
            imputed_options = {'0': "Use LEA's impute", '1': 'Use Built-in Python Impute (most common genotype)'}
            impute_method = userInputValidation('Select Preferred Impute Method\n' + '\n'.join(
                [k + '- ' + v for k, v in imputed_options.items()]), imputed_options)
        else:
            impute_method = params['impute_method']



        if lfmm_region == '0':
            lfmm_snp = snp_ds.data
        elif lfmm_region == '1':
            if region_dict is None:
                region_dict = userInputValidation("Enter SNP region(s) of interest   \n "
                                    "(can be an contig name (ex. 2L) or position ranges (ex. {contig_name}:{start_pos}-{end_pos})\n"
                                    "multiple ranges should be seperated by a ;", snp_ds)
            lfmm_snp = snp_ds.getSNPsInRegion(region_dict)
        elif lfmm_region == '2':
            lfmm_snp = pca_filtered_snp
        else:
            print('Not a valid response')

        pca_pruned_filename = 'pca_pruned_region.geno'
        result_export_file_name = 'LFMM_Results_' + snp_filename.replace('.geno', '.csv')

        if lfmm_snp is None:
            print('No LFMM data')
            return

        if impute_method == '0':
            is_imputed = "FALSE"
            dropped_non_variant = "FALSE"
        else:
            # Preprocess both test and pruned SNPs so R skips slow snmf() imputation
            lfmm_snp = snp_ds.preprocessLFMMdata(lfmm_snp)
            pca_filtered_snp = snp_ds.preprocessLFMMdata(pca_filtered_snp)
            is_imputed = "TRUE"
            dropped_non_variant = "TRUE"

        snp_ds.convertToGeno(pca_pruned_filename, pca_filtered_snp)
        snp_ds.convertToGeno(snp_filename, lfmm_snp)

        # Extract variant coordinates AFTER dropInvariantSites() so row indices match R's output 1-to-1
        index_to_pos_id = lfmm_snp[['variant_contig', 'variant_position', 'variant_pos_id']].to_dataframe()
        contig_map = {k: v for k, v in enumerate(lfmm_snp.attrs['contigs'])}
        index_to_pos_id['variant_contig'] = index_to_pos_id['variant_contig'].map(contig_map)

        # Align environmental sample order to match the exact column order of the .geno files
        env_ds.data = env_ds.data.sel(sample_id=lfmm_snp['sample_id'].values)
        env_ds.convertoEnv(env_filename, selected_vars)

        snp_ds.convertToGeno(pca_pruned_filename, pca_filtered_snp)
        snp_ds.convertToGeno(snp_filename, lfmm_snp)


        lfmm = LFMM(snp_filename, index_to_pos_id, env_filename, k, selected_vars, result_export_file_name,
                    pca_pruned_filename)
        lfmm.run(dropped_non_variant, is_imputed)

        return lfmm,result_export_file_name

    def compleWorkflow(self,dataset_files={},params={}):
        """Run the full pipeline: data loading, population structure, LFMM, genome annotation, and plotting.

             :param dataset_files: Optional dict mapping ``'SNP'`` and ``'Env'`` to ``(name, filename)`` tuples.
             :type dataset_files: dict
             :param params: Nested configuration dictionary containing ``'Pop'`` and ``'LFMM'`` parameter dicts.
             :type params: dict
             """
        self.loadData(dataset_files=dataset_files)
        snp_ds = self.snp_ds
        env_ds = self.env_ds
        if params['Pop']['color'] is not None:
            color =  params['Pop']['color']
        else:
            color = None

        if self.snp_ds is None or self.env_ds is None:
            print('Ending Early')
            return
        pca_wf = PopulationWorkflow(snp_ds)
        pca_wf.colorSamples(env_ds,color)
        pca_filtered_snp, pca_results = pca_wf.runPopulationAnalysis(color_val=color)

        ##GEA Analysis

        if 'LFMM' in params.keys():
            lfmm_params = params['LFMM']
        else:
            lfmm_params = None

        lfmm,result_export_file_name = self.runLFMMAnalysis(pca_filtered_snp,lfmm_params)

        print('get results from LFMM')
        lfmm_results = lfmm.getResults(result_export_file_name, lfmm_params['selected_env_vars'])
        # get the first selected contig ONLY (temporarily hardcoded for reproducibility purposes)
        contig = '2L'
        for var in lfmm_params['selected_env_vars']:

            significant_snps = lfmm_results[
                lfmm_results['Significant Association (Adj P-Value) for ' +var]].index

            suggested_snps = lfmm_results[
                lfmm_results['Suggested Association (Raw P-Value) for '+var]].index


            total_sig_snps = len(significant_snps)
            total_sug_snps = len(suggested_snps)
            print(total_sig_snps, 'significant SNPs')
            print(total_sug_snps, 'suggested SNPs')
            print(suggested_snps)
            genome = self.snp_ds.taxon
            selected_sig_genome_features = genome.getSignificantAnnotations([(contig, snp) for snp in significant_snps])
            suggested_sig_genome_features = genome.getSignificantAnnotations([(contig, snp) for snp in suggested_snps])



            if len(selected_sig_genome_features) > 0:
                num_snp_by_type = selected_sig_genome_features.groupby('type')['source'].count()
                num_snp_by_feature_w_id = \
                selected_sig_genome_features.groupby(['ID', 'source', 'type', 'contig', 'start', 'end',
                                                      'strand', 'phase', 'description'])['Significant SNP'].count()

                print(selected_sig_genome_features.head(50))
                print(num_snp_by_type)
                print(num_snp_by_feature_w_id)
                if len(lfmm_params['selected_env_vars'])>1:
                    selected_sig_genome_features.to_csv(report_folder + var + '_sig_genome_features.csv')
                else:
                    selected_sig_genome_features.to_csv(report_folder + 'sig_genome_features.csv')



            if len(suggested_sig_genome_features) > 0:
                num_snp_by_type = suggested_sig_genome_features.groupby('type')['source'].count()
                num_snp_by_feature_w_id = \
                    suggested_sig_genome_features.groupby(['ID', 'source', 'type', 'contig', 'start', 'end',
                                                           'strand', 'phase', 'description'])['Significant SNP'].count()

                print(suggested_sig_genome_features.head(50))
                print(num_snp_by_type)
                print(num_snp_by_feature_w_id)
                if len(lfmm_params['selected_env_vars']) > 1:
                    suggested_sig_genome_features.to_csv(report_folder + var + '_suggested_genome_features.csv')
                else:
                    suggested_sig_genome_features.to_csv(report_folder + 'suggested_genome_features.csv')

        #currently only first var
        pos_with_p_values = lfmm.getPvalues()
        createManhattanPlot(pos_with_p_values)