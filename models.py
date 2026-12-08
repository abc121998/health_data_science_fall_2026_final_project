import subprocess
import pandas as pd
from datasets import SNPDataset, EnvDataset
import xarray as xr
output_folder = 'Output/'

class model:

    def __init__(self):
        self.name = None
        self.type = None
        self.results = None

#Linear Model

#Latent Factor Mixed Models
class LFMM(model):
    def __init__(self,geno:str,env:str,K:int,vars:list,output_file:str,pruned='',name='LFMM'):
        self.name = name
        self.type = 'EAA'
        self.language = 'R'
        self.vars = vars
        self.geno_file = geno
        self.pruned_file = pruned
        self.env_file = env
        self.K = K
        self.output_file = output_file

    def run(self):
        if self.pruned_file == '':
            LD_pruned_snp = self.geno_file
        else:
            LD_pruned_snp = self.pruned_file
        #print(LD_pruned_snp)

        args = [output_folder+self.geno_file,output_folder+LD_pruned_snp,output_folder+self.env_file,str(self.K),
                output_folder+self.output_file]

        try:
            print(args)
            subprocess.run(["Rscript","LFMM.r",*args], capture_output=True,text=True, check=True)
        except subprocess.CalledProcessError as e:
            print(f"Command failed with exit code {e.returncode}")
            print(f"Error output:\n{e.stderr}")

    def getResults(self):
        pass