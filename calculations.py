from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import numpy as np
import allel
from skbio import DistanceMatrix
from skbio.tree import nj

def calculatePCA(data):
    cleaned_data = qc_PCA(data)
    pca = allel.pca(cleaned_data)
    return pca
    #pca = PCA(n_components=2)

def qc_PCA(data):
    #check if any samples are 5% missing, drop if they are
    samples_missingness = data['call_dosage'].isnull().mean(dim=['variants']).to_dataframe()
    sample_is_over_threshold = samples_missingness['call_dosage'] > .05
    if sample_is_over_threshold.sum() > 0:
        print(sample_is_over_threshold.sum(),'samples are missing over',.05*100,'% of positions so will be dropped')
        print(samples_missingness[sample_is_over_threshold])
        keep_samples = samples_missingness[~sample_is_over_threshold].index
        data = data.sel(samples=keep_samples)
    pos_missingness = data['call_dosage'].isnull().mean(dim=['samples']).to_dataframe()
    pos_is_over_threshold = pos_missingness['call_dosage'] > .05
    if pos_is_over_threshold.sum() > 0:
        print(pos_is_over_threshold.sum(),'samples are missing over',.05*100,'% of positions so will be dropped')
        print(pos_missingness[pos_is_over_threshold])
        keep_pos = pos_missingness[~pos_is_over_threshold].index
        data = data.sel(variants=keep_pos)

    imputed_data = data['call_dosage'].values

    mean_vals = np.nanmean(imputed_data)

    imputed_data = np.where(np.isnan(imputed_data),mean_vals,imputed_data)

    imputed_data = imputed_data[np.std(imputed_data,axis=1)>0]
    return imputed_data






