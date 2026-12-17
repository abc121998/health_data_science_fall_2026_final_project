import subprocess
import os
from pathlib import PurePosixPath
import pandas as pd
import numpy as np
import allel
import plotly.express as px
from genie_framework.config import  OUTPUT_FOLDER,LFMM_SCRIPT, PROJECT_ROOT


output_folder = str(OUTPUT_FOLDER) + "/"

class model:

    """Base class for population structure and genotype-environment association models."""
    def __init__(self):
        self.name = None
        self.type = None
        self.results = None



class PCA(model):

    """Runs quality control, missing data imputation, MAF filtering, and PCA on SNP dosages."""
    def __init__(self,data):
        self.name = 'PCA'
        self.type = 'Population Structure'
        self.language = 'Python'
        self.data = data


    def qc_PCA(self, threshold=.05):
        """Filter high-missingness samples/variants, mean-impute missing dosages, and apply MAF >= 0.1.

              :param threshold: Maximum allowed missingness proportion per sample and per variant.
              :type threshold: float
              :return: Tuple of ``(cleaned_dosage_matrix, retained_sample_ids)``.
              :rtype: tuple[np.ndarray, np.ndarray]
              """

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

        # allel.pca does not accept NaNs; impute remaining missing calls with per-variant mean dosage
        imputed_data = data['call_dosage'].values.astype(float)

        row_means = np.nanmean(imputed_data, axis=1, keepdims=True)
        imputed_data = np.where(np.isnan(imputed_data), row_means, imputed_data)

        # Filter out rare variants (MAF < 0.1) so singleton noise does not distort top PCs
        allele_freq = np.mean(imputed_data, axis=1) / 2.0
        maf = np.minimum(allele_freq, 1.0 - allele_freq)
        imputed_data = imputed_data[maf >= .1]

        return imputed_data, data['samples'].values



    def calculatePCA(self):
        """Run QC and compute Principal Component Analysis via scikit-allel.

                :return: Tuple of ``(coords, pca_model)`` returned by ``allel.pca()``.
                :rtype: tuple
                """
        cleaned_data, kept_samples = self.qc_PCA()
        pca = allel.pca(cleaned_data)
        self.results = pca
        return pca

    def plotPCA(self,plot,color=None):
        """Generate an interactive Plotly scree bar chart or 2D PCA scatter plot.

                :param plot: Plot type (``'bar'`` or ``'scatter'``).
                :type plot: str
                :param color: Optional tuple of ``(label_name, color_values)`` for coloring scatter points.
                :type color: tuple or None
                :return: Interactive Plotly figure, or None if plot type is invalid.
                :rtype: plotly.graph_objects.Figure or None
                """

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


class LFMM(model):

    """Wraps R-based Latent Factor Mixed Modeling (LEA::lfmm2) via subprocess."""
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
        """Execute the external ``lfmm.R`` script with configured input, pruning, and environment files.

                :param already_nonvariant: String boolean (``'TRUE'`` or ``'FALSE'``) indicating if invariant sites were dropped.
                :type already_nonvariant: str
                :param already_imputed: String boolean (``'TRUE'`` or ``'FALSE'``) indicating if missing genotypes were imputed.
                :type already_imputed: str
                """
        if self.pruned_file == '':
            LD_pruned_snp = self.geno_file
        else:
            LD_pruned_snp = self.pruned_file
        #print(LD_pruned_snp)
        # Convert paths to relative POSIX strings and run from PROJECT_ROOT so Python and R resolve identical paths
        output_relative_path = PurePosixPath(os.path.relpath(OUTPUT_FOLDER, PROJECT_ROOT)).as_posix() + '/'
        lfmm_relative_path = PurePosixPath(os.path.relpath(LFMM_SCRIPT, PROJECT_ROOT)).as_posix()
        args = [output_relative_path + self.geno_file, output_relative_path + LD_pruned_snp, output_relative_path + self.env_file, str(self.K),
                output_relative_path + self.output_file, already_nonvariant, already_imputed]

        try:
            subprocess.run(["Rscript", lfmm_relative_path, *args], cwd=PROJECT_ROOT,capture_output=True, text=True, check=True)
        except subprocess.CalledProcessError as e:
            print(f"Command failed with exit code {e.returncode}")
            print(f"Error output:\n{e.stderr}")

    def getResults(self,file, vars, raw_alpha=.00005,adj_alpha=.05):
        """Load LFMM output p-values/z-scores and flag suggested and FDR-significant associations.

                :param file: CSV filename inside ``OUTPUT_FOLDER`` generated by ``lfmm.R``.
                :type file: str
                :param vars: List of environmental variable names tested.
                :type vars: list[str]
                :param raw_alpha: Raw p-value cutoff for suggestive associations.
                :type raw_alpha: float
                :param adj_alpha: Benjamini-Hochberg adjusted p-value cutoff for significant associations.
                :type adj_alpha: float
                :return: DataFrame with renamed columns and boolean significance flags.
                :rtype: pd.DataFrame
                """
        # lfmm.R exports all raw p-values first, followed by all adj p-values, then all z-scores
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
        return lfmm_results

    def getPvalues(self):
        """Combine LFMM raw p-values with genomic coordinates formatted for Manhattan plotting.

             :return: DataFrame with columns ``['#CHROM', 'POS', 'P']``.
             :rtype: pd.DataFrame
             """
        index_to_pos_id = self.snp_ids
        lfmm_results = self.results

        lfmm_results_w_ids = pd.concat([lfmm_results.reset_index(drop=True),
                                        index_to_pos_id.reset_index(drop=True)], axis=1)
        # print(lfmm_results_w_ids)
        pos_with_p_values = lfmm_results_w_ids.dropna(
            subset=['variant_contig', self.vars[0]+' (raw p-value)'])
        pos_with_p_values = pos_with_p_values[
            ['variant_contig', 'variant_position',self.vars[0]+ ' (raw p-value)']]
        pos_with_p_values.columns = ['#CHROM', '#POS', 'P']
        return pos_with_p_values


