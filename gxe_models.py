import subprocess

class model:

    def __init__(self):
        self.name = None
        self.type = None
        self.results = None

#Linear Model

#Latent Factor Mixed Models
class LFMM(model):
    def __init__(self,geno,env,K,vars,name='LFMM'):
        self.name = name
        self.type = 'EAA'
        self.language = 'R'
        self.vars = vars
        self.geno = geno
        self.env = env
        self.K = K

    def runLFMM(self):
        pass
