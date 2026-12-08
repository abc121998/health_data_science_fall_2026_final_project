
import pandas as pd
import numpy as np
import plotly.express as px
import rasterio
import os
from plotly.subplots import make_subplots
import plotly.graph_objects as go
import sgkit as sg
import xarray as xr
from datasets import SNPDataset,EnvDataset
from genomes import Mosquito
from models import LFMM
from reporting import renderNJTTree
input_folder = 'Data/'
output_folder = 'Output/'

if __name__ == "__main__":

    mosquito_genome = Mosquito()
    snp_ds = SNPDataset('Cameroon Mosquito Genome',mosquito_genome)
    snp_ds.loadData(input_folder+'local_geno.zarr')
   # print(snp_ds.data)

    env_ds = EnvDataset('Climate of Collection Sites')
    env_ds.loadData(input_folder+'gambiae_samples_w_climate.csv')
    selected_vars = ['Mean Daily Max Temp in Warmest Month','Annual Precipitation']

   # print(env_ds.data)
    full_geno = 'genome_wide.geno'
    contig_3L_geno = 'contig_3L.geno'
    contig_2L_geno = 'contig_2L.geno'
    ld_pruned_geno = 'pruned_snp.geno'
    env_file = 'sample_x_high_temp.env'
    #snp_ds.convertToGeno(geno)
    #env_ds.convertoEnv(env_file,selected_vars)
    #contig_3l = snp_ds.getSNPsInRegion({'3L':[]})

    #print(contig_3l)

    #snp_ds.convertToGeno('contig_3L.geno', contig_3l)
    contig_2L = snp_ds.getSNPsInRegion({'2L': []})
    snp_ds.convertToGeno('contig_2L.geno', contig_2L)

    regions = {'3L': [(15_000_000, 41_000_000)]}


    pruned_snp = snp_ds.pruneSNPs(regions)
    #snp_ds.convertToGeno(ld_pruned_geno,pruned_snp)
    #print(pruned_snp)

    K = 1
   # lfmm_3L = LFMM(contig_3L_geno, env_file,K,selected_vars,'LFMM_Results_3L.csv',ld_pruned_geno)
   # lfmm_3L.run()

    lfmm_2L = LFMM(contig_2L_geno, env_file, K, selected_vars, 'LFMM_Results_2L.csv',ld_pruned_geno)
    lfmm_2L.run()
    #pca = snp_ds.getPCABySNP(regions)
   # print(pca)

    #tree = snp_ds.createNJTree()
    #renderNJTTree(tree)