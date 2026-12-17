import subprocess
import os
from pathlib import PurePosixPath
import pandas as pd
import numpy as np
import allel
import plotly.express as px
from GEnie_framework.config import  OUTPUT_FOLDER,LFMM_SCRIPT, PROJECT_ROOT


output_folder = str(OUTPUT_FOLDER) + "/"

class model:

    def __init__(self):
        self.name = None
        self.type = None
        self.results = None


#PCA Model
class PCA(model):
    def __init__(self,data):
        self.name = 'PCA'
        self.type = 'Population Structure'
        self.language = 'Python'
        self.data = data


    def qc_PCA(self, threshold=.05):
        data = self.data
        # check if any samples are 5% missing, drop if they are
        samples_missingness = data['call_dosage'].isnull().mean(dim=['variants']).compute()
        keep_samples = samples_missingness <= threshold
        if (~keep_samples).sum() > 0:
            print((~keep_samples).sum(), 'samples are missing over', threshold * 100, '% of positions and so will be dropped')
            data = data.sel(samples=keep_samples)

        # check if any samples are 5% missing, drop if they are
        pos_missingness = data['call_dosage'].isnull().mean(dim=['samples']).compute()
        keep_pos = pos_missingness <= threshold
        if (~keep_pos).sum() > 0:
            print((~keep_pos).sum().values, 'positions are missing in over', threshold * 100,
                  '% of samples and so will be dropped')
            data = data.sel(variants=keep_pos)

        imputed_data = data['call_dosage'].values.astype(float)

        row_means = np.nanmean(imputed_data, axis=1, keepdims=True)
        imputed_data = np.where(np.isnan(imputed_data), row_means, imputed_data)

        allele_freq = np.mean(imputed_data, axis=1) / 2.0
        maf = np.minimum(allele_freq, 1.0 - allele_freq)
        imputed_data = imputed_data[maf >= .1]

        return imputed_data, data['samples'].values



    def calculatePCA(self):
        cleaned_data, kept_samples = self.qc_PCA()
        pca = allel.pca(cleaned_data)
        self.results = pca
        return pca

    def plotPCA(self,plot,color=None):


        pca = self.results
        if plot == 'bar':
            fig = px.bar(pca[1].explained_variance_ratio_, width=700, height=300).update_layout(showlegend=False,
                                                                                      xaxis_title='PCA Component',
                                                                                      yaxis_title='Explained Variance Ratio',
                                                                                      title='Variance Explained By PCA Component')
        elif plot == 'scatter':
            pca_df = pd.DataFrame(pca[0][:, :2])
            pca_df.columns = ['PCA Component 1', 'PCA Component 2']

            if color:
                pca_df[color[0]] = color[1]
                fig = px.scatter(pca_df, x='PCA Component 1', y='PCA Component 2',color=color[0])
            else:
                fig = px.scatter(pca_df, x='PCA Component 1', y='PCA Component 2')
        else:
            print('invalid plot type')
            return
        #fig.show()
        return fig

#Latent Factor Mixed Models
class LFMM(model):
    def __init__(self,geno:str,snp_ids:list,env:str,K:int,vars:list,output_file:str,pruned='',name='LFMM'):
        self.name = name
        self.type = 'EAA'
        self.language = 'R'
        self.vars = vars
        self.geno_file = geno
        self.snp_ids = snp_ids
        self.pruned_file = pruned
        self.env_file = env
        self.K = K
        self.output_file = output_file

    def run(self,already_nonvariant="FALSE",already_imputed="FALSE"):
        if self.pruned_file == '':
            LD_pruned_snp = self.geno_file
        else:
            LD_pruned_snp = self.pruned_file
        #print(LD_pruned_snp)
        output_relative_path = PurePosixPath(os.path.relpath(OUTPUT_FOLDER, PROJECT_ROOT)).as_posix() + '/'
        lfmm_relative_path = PurePosixPath(os.path.relpath(LFMM_SCRIPT, PROJECT_ROOT)).as_posix()
        args = [output_relative_path + self.geno_file, output_relative_path + LD_pruned_snp, output_relative_path + self.env_file, str(self.K),
                output_relative_path + self.output_file, already_nonvariant, already_imputed]

        try:
            print(lfmm_relative_path)
            print(args)
            print("Looking for R script at:", LFMM_SCRIPT)
            print("Exists?:", LFMM_SCRIPT.exists())
            subprocess.run(["Rscript", lfmm_relative_path, *args], cwd=PROJECT_ROOT,capture_output=True, text=True, check=True)
        except subprocess.CalledProcessError as e:
            print(f"Command failed with exit code {e.returncode}")
            print(f"Error output:\n{e.stderr}")

    def getResults(self,file, vars, raw_alpha=.00005,adj_alpha=.05):
        lfmm_value_types = ['raw p-value', 'adj p-value', 'z-score']
        new_cols = [v + ' (' + c + ')' for v in vars for c in lfmm_value_types]
        lfmm_results = pd.read_csv(output_folder + file)
        lfmm_results.columns = new_cols
        for var in vars:
            lfmm_results['Suggested Association (Raw P-Value) for ' + var] = lfmm_results[
                                                                                 var + ' (raw p-value)'] < raw_alpha
            lfmm_results['Significant Association (Adj P-Value) for ' + var] = lfmm_results[
                                                                                   var + ' (adj p-value)'] < adj_alpha
        self.results = lfmm_results
        #print(self.snp_ids)
        return lfmm_results

    def getPvalues(self):
        index_to_pos_id = self.snp_ids
        lfmm_results = self.results

        lfmm_results_w_ids = pd.concat([lfmm_results.reset_index(drop=True),
                                        index_to_pos_id.reset_index(drop=True)], axis=1)
        # print(lfmm_results_w_ids)
        pos_with_p_values = lfmm_results_w_ids.dropna(
            subset=['variant_contig', self.vars[0]+' (raw p-value)'])
        pos_with_p_values = pos_with_p_values[
            ['variant_contig', 'variant_position',self.vars[0]+ '(raw p-value)']]
        pos_with_p_values.columns = ['#CHROM', '#POS', 'P']
        return pos_with_p_values


