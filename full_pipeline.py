
import pandas as pd
import numpy as np
import plotly.express as px
import rasterio
import os
from plotly.subplots import make_subplots
import plotly.graph_objects as go
import sgkit as sg
import xarray as xr
import plotly.io as pio

# Explicitly ensure the browser renderer is active
pio.renderers.default = "browser"

from datasets import Dataset,SNPDataset,EnvDataset
from genomes import Mosquito, Genome
from models import LFMM,PCA
from reporting import renderNJTTree

raw_data_folder = 'Data/'
input_folder = 'Input/'
output_folder = 'Output/'
report_folder = 'Reports/'
import malariagen_data

def countAltAlleles(snp):
    sum_variants = snp.sum(dim='ploidy').where(~(snp < 0).any('ploidy'),9).astype(np.int8)
    return sum_variants

def getResults(file,vars,raw_alpha=.00005,adj_alpha=.05):

    lfmm_value_types = ['raw p-value','adj p-value','z-score']
    new_cols = [v+' ('+c+')' for v in vars for c in lfmm_value_types]
    lfmm_results = pd.read_csv(output_folder+file)
    lfmm_results.columns = new_cols
    for var in vars:
        lfmm_results['Suggested Association (Raw P-Value) for ' + var] = lfmm_results[var + ' (raw p-value)'] < raw_alpha
        lfmm_results['Significant Association (Adj P-Value) for '+var] = lfmm_results[var+' (adj p-value)']<adj_alpha
    return lfmm_results

#genome.sel(variants=reduce(operator.or_, subsets))
def getSignificantAnnotations(signficant_snps,anno_type='features'):
    if anno_type == 'features':
        genome_features = ag3.genome_features()
        overlapping_regions = pd.DataFrame()
        for contig,pos in signficant_snps:
            #print(contig,pos)
            temp = genome_features[(genome_features['type'] != 'chromosome') & (genome_features['contig'] == contig) &
                (genome_features['start']<=pos) & (genome_features['end']>=pos)]
            temp['Significant SNP'] = contig + ":" + str(pos)
            overlapping_regions = pd.concat([overlapping_regions,temp])
        return overlapping_regions
    elif anno_type == 'sites':
        site_annotations = pd.DataFrame()
        for contig,pos in signficant_snps:
            new_anno = ag3.site_annotations(region=contig+':'+str(pos))
            site_annotations.append([site_annotations,new_anno])
        return site_annotations
    else:
        print('No known annotation type')
        return

def getPosIds(region,model_results):
    sum_variants = countAltAlleles(region)
    index_to_pos_id = sum_variants.coords.to_dataframe()
    #snp_index = ['variant_contig','variant_position']
    print(len(model_results))
    print(len(index_to_pos_id))
    results_w_pos_id = pd.concat([model_results,index_to_pos_id],axis=1)
    return results_w_pos_id


def fileInFolder(folder,file):
    if file in os.listdir(folder):
        return True
    return False

def userInputValidation(question,valid_type):
    #response = None
    if type(valid_type) is dict:
        response = input(question)

        while response not in valid_type.keys():
            response = input('Not a valid response.\n Should be one of the following:\n'+
                             '\n'.join([k+'- '+v for k,v in valid_type.items()]))
    elif valid_type == 'int':
        while True:
            try:
                response = int(input(question))
                break
            except ValueError:
                print('Error: Wrong data type. Please enter an integer')
    elif valid_type == 'snp call':
        while response is None:
            response = snp_ds.convertTextToRegionsDict(input(question))
    else:
        response = input(question)
        while valid_type == 'binary' and response not in ['0','1']:
            response = input('Either a 0 or 1 is expected, try again')
        while valid_type == '.zarr' and '.zarr' not in response:
            response = input('A .zarr file is expected, try again')
        while valid_type == '.csv' and '.csv' not in response:
            response = input('A .csv file is expected, try again')
        while valid_type == '.geno' and '.gemo' not in response:
            response = input('A .geno file is expected, try again')

    return response

def selectVars(vars):
    num_of_vars = userInputValidation('How many variables will be chosen from the analysis?','int')
    print('This dataset has '+str(vars)+' variables')
    selected_vars = []
    for i,col in enumerate(vars):
        print('['+str(i)+']: '+str(vars))
    for i in range(num_of_vars):
        selected_index = userInputValidation('Enter the num associated with the desired variable:', 'int')
        selected_vars.append(vars[selected_index])
    return selected_vars

def addNewDataset(dataset_type):
    if dataset_type == 'SNP':
        mosquito_genome = Mosquito()
        snp_ds_name = input('Enter SNP dataset name')
        snp_ds = SNPDataset(snp_ds_name, mosquito_genome)
        snp_ds_file = userInputValidation('Enter SNP dataset file (should be a .zarr in the input folder)','.zarr')
        while fileInFolder(input_folder,snp_ds_file) == False:
            snp_ds_file = userInputValidation('File doesnt exist in Input folder, try again', '.zarr')
        snp_ds.loadData(input_folder + snp_ds_file)
        return snp_ds
    if dataset_type == 'Env':
        env_ds_name = input('Enter Env dataset name')
        env_ds = EnvDataset(env_ds_name)
        env_ds_file = userInputValidation('Enter Env dataset file (should be a .csv in the input folder)', '.csv')
        while fileInFolder(input_folder, env_ds_file) == False:
            env_ds_file = userInputValidation('File doesnt exist in Input folder, try again', '.csv')
        env_ds.loadData(input_folder + env_ds_file)
        return env_ds

def SelectSNPRegion(snp_ds:SNPDataset):
    region_dict = userInputValidation("Enter SNP region(s) of interest   \n "
                                   "(can be an contig name (ex. 2L) or position ranges (ex. {contig_name}:{start_pos}-{end_pos})\n"
                                   "multiple ranges should be seperated by a column", 'snp call')
    return region_dict#,snp_ds.getSNPsInRegion(region_dict)


def preprocessLFMMdata(snp):
    pass

def runPopulationAnalysis(snp_ds,color_val=None,file_prefix=''):
    print('Starting Population Structure Analysis...')
    options = {'0':'genome-wide','1':'default region','2':'custom region(s)'}

    snp_is_filtered = userInputValidation(  'Do you want the whole genome or a specific region?\n' + '\n'.join([k + '- ' + v for k, v in options.items()])
                                            ,options)
    if snp_is_filtered == '0':
        pca_pruned_snp = snp_ds.pruneSNPs()
    elif snp_is_filtered=='1':
        pca_pruned_snp = snp_ds.pruneSNPs({'3L': [(15_000_000, 41_000_000)]})
    elif snp_is_filtered=='2':
        pca_region_dict = SelectSNPRegion(snp_ds)
        pca_pruned_snp = snp_ds.pruneSNPs(pca_region_dict)
    else:
        print('Invalid option')
        return
   # print(pca_pruned_snp)
    pca = PCA(pca_pruned_snp)
    pca_results = pca.calculatePCA()

    pca_bar_fig = pca.plotPCA('bar')
    pca_bar_fig.write_html(report_folder+'pca_bar.html')
    if color_val:
        color_key = (color_val,pca_pruned_snp[color_val])
        pca_scatter_fig = pca.plotPCA('scatter',color = color_key)
        pca_scatter_fig.write_html(report_folder+'pca_scatter.html')
    else:
        pca_scatter_fig = pca.plotPCA('scatter')
        pca_scatter_fig.write_html(report_folder + 'pca_scatter.html')
    nj_tree = snp_ds.createNJTree()
    renderNJTTree(nj_tree)

    input('Completed Population Structure Analysis...\nPress enter to continue')
    return pca_pruned_snp,pca_results

def runLFMMAnalysis(snp_ds,env_ds,pca_filtered_snp):
    print('Starting GEA/LFMM Analysis...')

    # ask user to decide on K
    k = userInputValidation('Enter the num of ancestoral populations (K):','int')
    snp_filename = userInputValidation('Enter the desired name for the new geno file of biallelic SNP calls', 'geno')
    pruned_file_name = 'pruned_' + snp_filename
    result_export_file_name = 'LFMM_Results_' + snp_filename.replace('.geno', '.csv')
    env_filename = userInputValidation('Enter the desired name for the new env file', 'env')
    all_env_vars = env_ds.getDataVars()
    selected_vars = selectVars(all_env_vars)
    env_ds.convertoEnv(env_filename, selected_vars)
    snp_ds.convertToGeno(pruned_file_name, pca_filtered_snp)
    options = {'0': 'Genome-Wide', '1': 'New Region(s)', '2': 'Same as PCA'}
    lfmm_region = userInputValidation(
        'Select the Region(s) For the LFMM Model Testing\n' + '\n'.join([k + '- ' + v for k, v in options.items()]),options)

    if lfmm_region == '0':
        #  full_geno = 'genome_wide.geno'
        snp_ds.convertToGeno(snp_filename)
        # pruned_snp = snp_ds.pruneSNPs()
    elif lfmm_region == '1':
        region_dict = SelectSNPRegion(snp_ds)
        lfmm_filtered_snp = snp_ds.get_regions(region_dict)
        snp_ds.convertToGeno(snp_filename, lfmm_filtered_snp)
    elif lfmm_region == '2':
        snp_ds.convertToGeno(snp_filename, pca_filtered_snp)
    else:
        print('Not a valid response')

    # lfmm = LFMM(snp_filename, env_filename, k, selected_vars, result_export_file_name, pruned_file_name)
    # lfmm.run()
ag3 = malariagen_data.Ag3()

if __name__ == "__main__":

    #mosquito_genome = Mosquito()
    #snp_ds = addNewDataset('SNP')
   # env_ds = addNewDataset('Env')
    #

    mosquito_genome = Mosquito()
    snp_ds = SNPDataset('SNP', mosquito_genome)
    snp_ds.loadData(input_folder + 'local_geno.zarr')
    env_ds = EnvDataset('Env')

    env_ds.loadData(input_folder + 'wild_gambiae_samples_w_temp.csv')

    #print(snp_ds.data)
   # print(env_ds.data)
   # print(snp_ds.data.coords)
   # print(env_ds.data.coords)
    color='admin1_name'
    snp_ds.mergeData(env_ds.data[color],on={'sample_id':'samples'})
    snp_ds.data[color] = snp_ds.data[color].as_numpy()
    #print(snp_ds.data)

    pca_filtered_snp, pca_results = runPopulationAnalysis(snp_ds,color_val=color)

    ##GEA Analysis
    # env_file = 'sample_x_high_temp.env'
    runLFMMAnalysis(snp_ds, env_ds, pca_filtered_snp)
    #


    """
    

   
   # print(snp_ds.data)

    env_ds = EnvDataset('Climate of Collection Sites')
    env_ds.loadData(input_folder+'wild_gambiae_samples_w_temp.csv')
   # print(env_ds.data)
    all_env_vars = env_ds.getDataVars()
    selected_vars = selectVars(all_env_vars)
    print(selected_vars)
    #selected_vars = ['Mean Daily Max Temp in Warmest Month','Annual Precipitation']

   # print(env_ds.data)
  
   
    ld_pruned_geno = 'pruned_snp.geno'
    env_file = 'sample_x_high_temp.env'
    #
    #env_ds.convertoEnv(env_file,selected_vars)
   # contig_3l = snp_ds.getSNPsInRegion({'3L':[
   ]})
   # print(snp_ds.data)
    #print(contig_3l)

    #snp_ds.convertToGeno('contig_3L.geno', contig_3l)
   
  #  print(len(index_to_pos_id_2L))
    #print(contig_2L)
  #  snp_ds.convertToGeno('contig_2L.geno', contig_2L)

    #


    #pruned_snp = snp_ds.pruneSNPs(regions)
    #index_to_pos_id_pruned = pruned_snp['variant_pos_id'].to_dataframe()
    #snp_ds.convertToGeno(ld_pruned_geno,pruned_snp)
    #print(pruned_snp)

   # K = 1
   # lfmm_3L = LFMM(contig_3L_geno, env_file,K,selected_vars,'LFMM_Results_3L.csv',ld_pruned_geno)
   # lfmm_3L.run()
   # lfmm_3L_pruned_output ='LFMM_Results_3L_pruned.csv'
   # lfmm_3L_pruned = LFMM(ld_pruned_geno, index_to_pos_id_pruned,env_file,K,selected_vars,'LFMM_Results_3L_pruned.csv',ld_pruned_geno)
  #  lfmm_3L_pruned.run()
   # results_df = lfmm_3L_pruned.getResults(lfmm_3L_pruned_output, selected_vars)
    #lfmm_2L_output ='LFMM_Results_Contig_2L.csv'
    #lfmm_2L = LFMM(contig_2L_geno, index_to_pos_id_2L, env_file, K, selected_vars, lfmm_2L_output,ld_pruned_geno)

    #lfmm_2L.run()
    #pca = snp_ds.getPCABySNP(regions)
   # print(pca)
    #results_df = lfmm_2L.getResults(lfmm_2L_output, selected_vars)
    #
    
       # xr.merge([snp_ds.data.swap_dims({'samples': "sample_id"}), env_ds.data], join="left")
    categories = list(np.unique(env_ds.data['admin1_name'].values))
    sample_ids = env_ds.data[['sample_id','admin1_name']].to_dataframe().reset_index()
    print(sample_ids)
    color_dict = {categories[i]: px.colors.qualitative.Plotly[i] for i in range(len(categories))}
    color_samples = {str(i): color_dict[row['admin1_name']] for i, row in sample_ids.iterrows()}
    tree = snp_ds.createNJTree()
    #print(tree)
    renderNJTTree(tree,color_samples=color_samples)
    



    print('test')
    
    mosquito_genome = Mosquito()
    snp_ds = SNPDataset('Cameroon Mosquito Genome', mosquito_genome)
    snp_ds.loadData(input_folder + 'local_geno.zarr')
    # index_to_pos_id_2L_subset = []
    contig_2L = snp_ds.getSNPsInRegion({'2L': []})
    index_to_pos_id_2L = contig_2L['variant_pos_id'].to_dataframe()
    selected_vars = ['Mean Daily Max Temp in Warmest Month']
    lfmm_2L_output = 'LFMM_Results_Contig_2L.csv'

    genome_wide_snp = xr.open_dataset('Input/local_geno.zarr')
    g_calls = genome_wide_snp['genome_snp']
    g_calls = g_calls.chunk({"variants": 100_000, "samples": -1, "ploidy": -1})
    all_snp = genome_wide_snp.chunk({"variants": 100_000, "samples": -1, "ploidy": -1}).assign_attrs(
        contigs=ag3.contigs).rename({"genome_snp": "call_genotype"})
    all_snp = all_snp.assign_coords(
        variant_contig=("variants", all_snp["variant_contig"].values),
        variant_position=("variants", all_snp["variant_position"].values)
    )
    print('test')

   # contig_2L_subset_geno = 'contig_2L_15mb_to_30mb.geno'
   # lfmm_2L_subset_output = 'LFMM_Results_Contig_2L_15mb_to_30mb.csv'

   # regions = {'2L': [(15_000_000, 30_000_000)]}
    #print('test')
   # contig_2L_subset = snp_ds.getSNPsInRegion(regions)


    lfmm_results = getResults(lfmm_2L_output, selected_vars)
    #print(lfmm_results['Mean Daily Max Temp in Warmest Month (adj p-value)'].describe())
   # print(lfmm_results['Mean Daily Max Temp in Warmest Month (raw p-value)'].describe())
    significant_snps = lfmm_results[
        lfmm_results['Significant Association (Adj P-Value) for Mean Daily Max Temp in Warmest Month']].index

    suggested_snps =  lfmm_results[
        lfmm_results['Suggested Association (Raw P-Value) for Mean Daily Max Temp in Warmest Month']].index

    cur_contigs = all_snp.attrs['contigs']
    variant_contigs = np.array(cur_contigs)[all_snp['variant_contig'].values]
    variant_positions = ":" + all_snp['variant_position'].values.astype('str')
    var_position_id = np.char.add(variant_contigs, variant_positions)
   # print('test')
    index_to_pos_id  = pd.DataFrame(np.asarray(filtered_gt['variant_position'], dtype=np.float32)) #pd.DataFrame([i for i in range(15_000_000,30_000_000)])
    index_to_pos_id['variant_contig'] = '2L'
    index_to_pos_id.columns = ['variant_position','variant_contig']
    #print(len(index_to_pos_id))
    #print(len(lfmm_results))
    #index_to_pos_id = contig_2L_subset.coords.to_dataset().to_dataframe()
    lfmm_results_w_ids = pd.concat([lfmm_results,index_to_pos_id],axis=1)
    #print(lfmm_results_w_ids)
    pos_with_p_values = lfmm_results_w_ids.dropna(
        subset=['variant_contig', 'Mean Daily Max Temp in Warmest Month (raw p-value)'])
    pos_with_p_values = pos_with_p_values[
        ['variant_contig', 'variant_position', 'Mean Daily Max Temp in Warmest Month (raw p-value)']]
    pos_with_p_values.columns = ['#CHROM','POS', 'P']

    import matplotlib.pyplot as plt
    from qmplot import manhattanplot, qqplot
    print(pos_with_p_values)
    # generate manhattan plot and set an output file.
    ax = manhattanplot(pos_with_p_values,CHR='2L')
  #  ax.set_xlim([15_000_000, 30_000_000])

    plt.show()
    plt.savefig("output_manhattan_plot_v3.png")


    total_sig_snps = len(significant_snps)
    total_sug_snps = len(suggested_snps)

    selected_sig_genome_features = getSignificantAnnotations([('2L', snp) for snp in significant_snps])
    print(total_sig_snps, 'significant SNPs')
    print(total_sug_snps, 'significant SNPs')

    if len(selected_sig_genome_features)>0:
        num_snp_by_type = selected_sig_genome_features.groupby('type')['source'].count()
        num_snp_by_feature_w_id = selected_sig_genome_features.groupby(['ID','source','type','contig','start','end',
                                                                    'strand','phase','description'])['Significant SNP'].count()

        print(selected_sig_genome_features.head(50))
        print(num_snp_by_type)
        print(num_snp_by_feature_w_id)
        selected_sig_genome_features.to_csv('sig_genome_features_v2.csv')

    suggested_sig_genome_features = getSignificantAnnotations([('2L', snp) for snp in suggested_snps])

    if len(suggested_sig_genome_features) > 0:
        num_snp_by_type = suggested_sig_genome_features.groupby('type')['source'].count()
        num_snp_by_feature_w_id = \
        suggested_sig_genome_features.groupby(['ID', 'source', 'type', 'contig', 'start', 'end',
                                              'strand', 'phase', 'description'])['Significant SNP'].count()

        print(suggested_sig_genome_features.head(50))
        print(num_snp_by_type)
        print(num_snp_by_feature_w_id)
        suggested_sig_genome_features.to_csv('suggested_genome_features_v2.csv')

    
    
    #regions = {'2L': [(15_000_000, 30_000_000)]}
   # contig_2L_subset = snp_ds.getSNPsInRegion(regions)

 #   snp_ds.convertToGeno(contig_2L_subset_geno, contig_2L_subset)
  #  index_to_pos_id_2L_subset = [] #contig_2L_subset_geno['variant_pos_id'].to_dataframe()

    #lfmm_2L = LFMM(contig_2L_subset_geno, index_to_pos_id_2L_subset, env_file, K, selected_vars, lfmm_2L_subset_output, ld_pruned_geno)
   # lfmm_2L.run()

   



"""