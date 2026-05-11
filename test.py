import pandas as pd 
import json 
import cobra as cb

drugs_df = pd.read_csv("omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
drugs = list(drugs_df["DrugBank ID"].unique())


targets = ""
with open('analysis/Data/drug_target_UniprotID_all.json') as f:
    targets = json.load(f)

def converter_func(model='recon3D'):
    if model == 'recon2':
        with open('analysis/Data/uniprot_hgnc_converter.json') as f:
            return json.load(f)
    elif model == 'recon3D':
        with open('analysis/Data/Uniprot_Entrez_Converter.json', 'r', encoding='utf-8') as f:
            return json.load(f)
    elif model == 'recon301':
        with open('analysis/Data/converter301.json') as f:
            return json.load(f)
        
converter = converter_func()

def convert(target):
        """
        :param target: iterable item has target ids
        :return: converted version of ids depending on the converting file
        """
        r = []
        for t in target:
            try:
                r.append(converter[t])
            except:
                continue
        return r

def drug_target(drug_id):
        if(drug_id in targets):
            print(targets[drug_id])
            return convert(targets[drug_id])

def load_network_model(model):
    '''
    Loads metabolic network models in metabolitics.

    :param str model: model name
    '''
    if type(model) == str:
        if model in ['ecoli', 'textbook', 'salmonella']:
            return cb.test.create_test_model(model)
        elif model == 'recon2':
            return cb.io.load_json_model('datasets/network_models/recon2.json')
        elif model == 'recon3D':
            return cb.io.load_json_model('datasets/network_models/Recon3D.json')
        elif model == 'recon301':
            return cb.io.load_matlab_model('datasets/network_models/Recon3DModel_301.mat')
    if type(model) == cb.Model:
        return model
    
# for drug in drugs:
#     print("drug: ", drug)
#     print(drug_target(drug))

cb_model = load_network_model("recon3D")

# print("Recon3D".lower())