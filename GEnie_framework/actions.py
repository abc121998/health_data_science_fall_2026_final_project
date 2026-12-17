import os
from pathlib import Path
from GEnie_framework.datasets import SNPDataset, EnvDataset
from GEnie_framework.genomes import Mosquito
from GEnie_framework.config import INPUT_FOLDER

input_folder = str(INPUT_FOLDER) + "/"

def fileInFolder(folder,file):
    if file in os.listdir(folder):
        return True
    return False

def isValidExtension(path_name,valid_extensions:[]):
    file_path = Path(path_name)
    if file_path.suffix.lower() in valid_extensions:
        return True
    return False

def userInputValidation(question,valid_type):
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
    elif type(valid_type) == SNPDataset:
        response = None
        while response is None:
            response = valid_type.convertTextToRegionsDict(input(question))
    else:
        response = input(question)
        while valid_type == 'binary' and response not in ['0','1']:
            response = input('Either a 0 or 1 is expected, try again')
        while valid_type == '.zarr' and not isValidExtension(response,['.zarr']):
            response = input('A .zarr file is expected, try again')
        while valid_type == '.csv' and not isValidExtension(response,['.csv']):
            response = input('A .csv file is expected, try again')
        while valid_type == '.geno' and not isValidExtension(response,['.geno']):
            response = input('A .geno file is expected, try again')
        while valid_type == '.env' and not isValidExtension(response,['.env']):
            response = input('A .env file is expected, try again')

    return response

def selectVars(vars):
    num_of_vars = userInputValidation('How many variables will be chosen from the analysis?','int')
    print('This dataset has '+str(len(vars))+' variables')
    selected_vars = []
    for i,col in enumerate(vars):
        print('['+str(i)+']: '+str(vars[i]))
    for i in range(num_of_vars):
        selected_index = userInputValidation('Enter the num associated with the desired variable:', 'int')
        while selected_index > len(vars)-1 or selected_index < 0:
            selected_index =  userInputValidation('Out of Range (should be 0 to '+str(len(vars)-1)+'), Try again', 'int')
        selected_vars.append(vars[selected_index])
    return selected_vars

def addNewDataset(dataset_type,ds_name=None,ds_file=None):
    if dataset_type == 'SNP':
        mosquito_genome = Mosquito()
        if ds_name is None:
            snp_ds_name = input('Enter SNP dataset name')
        else:
            snp_ds_name = ds_name
        snp_ds = SNPDataset(snp_ds_name, mosquito_genome)
        if ds_file is None:
            snp_ds_file = userInputValidation('Enter SNP dataset file (should be a .zarr in the input folder)','.zarr')
            while fileInFolder(input_folder, snp_ds_file) == False:
                snp_ds_file = userInputValidation('File doesnt exist in Input folder, try again', '.zarr')
        else:
            if fileInFolder(input_folder, ds_file) == False:
                print('File doesnt exist in Input folder')
                return
            snp_ds_file = ds_file
        snp_ds.loadData(input_folder + snp_ds_file)
        return snp_ds

    if dataset_type == 'Env':
        if ds_name is None:
            env_ds_name = input('Enter Env dataset name')
        else:
            env_ds_name = ds_name
        env_ds = EnvDataset(env_ds_name)
        if ds_file is None:
            env_ds_file = userInputValidation('Enter Env dataset file (should be a .csv in the input folder)', '.csv')
            while fileInFolder(input_folder, env_ds_file) == False:
                env_ds_file = userInputValidation('File doesnt exist in Input folder, try again', '.csv')
        else:
            if fileInFolder(input_folder, ds_file) == False:
                print('File doesnt exist in Input folder')
                return
            env_ds_file = ds_file
        env_ds.loadData(input_folder + env_ds_file)
        return env_ds