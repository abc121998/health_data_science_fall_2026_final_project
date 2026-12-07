from datasets import SNPDataset, EnvDataset
#load datasets
def loadData():
    snp_data = SNPDataset("Genome Wide Biallelic SNP Calls").loadData('genome_wide_snp.zarr')
    env_data = EnvDataset("Sample Metadata (with Climate Vars)").loadData('sample_x_climate.csv')

#select variables
def selectVars(snp_data,env_data):
    pass
#choose model
def chooseModel(snp_data,env_data):
    pass
