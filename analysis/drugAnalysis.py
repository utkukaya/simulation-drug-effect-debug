# import json


# def drug_target_file():
#     with open('/arf/home/acakmak/metabOmics-main/analysis/Data/drug_target_UniprotID_all.json', 'r', encoding='utf-8') as f:
#         return json.load(f)


# def converter_func(model='recon3D'):
#     if model == 'recon2':
#         with open('/arf/home/acakmak/metabOmics-main/analysis/Data/uniprot_hgnc_converter.json') as f:
#             return json.load(f)
#     elif model == 'recon3D':
#         with open('/arf/home/acakmak/metabOmics-main/analysis/Data/Uniprot_Entrez_Converter.json', 'r', encoding='utf-8') as f:
#             return json.load(f)
#     elif model == 'recon301':
#         with open('/arf/home/acakmak/metabOmics-main/analysis/Data/converter301.json') as f:
#             return json.load(f)



# """def breastCancerDrugs():
#     with open('/home/enis/DrugAnalysis/metabolitics/analysis/Data/breast_cancer_drugs_set') as f:
#         return json.load(f)
# """

# class DrugReactionAnalysis:
#     def __init__(self, model='recon3D'):
#         """
#         :param drugs: iterable just has the id's of drugs
#         :param targets: dictionary keys are drug ids and values are target gene ids
#         :param converter: dictionary keys are in the type of target dictionary values, values are the type we want to
#         have
#         """
#         self.targets = drug_target_file()
#         self.converter = converter_func(model=model)

#     def drug_target(self, drug_id):
#         """
#         :param drug_id: string that has information about drugs id's and serves as a key in self.targets
#         :return:
#         """
#         return self.convert(self.targets[drug_id])

#     def convert(self, target):
#         """
#         :param target: iterable item has target ids
#         :return: converted version of ids depending on the converting file
#         """
#         r = []
#         for t in target:
#             try:
#                 r.append(self.converter[t])
#             except:
#                 continue
#         return r



import json

_targets_cache = None
_converter_cache = {}

def drug_target_file():
    global _targets_cache
    print("drug target file")
    if _targets_cache is None:
        with open('/arf/home/acakmak/metabOmics-main/analysis/Data/drug_target_UniprotID_all.json', 'r', encoding='utf-8') as f:
            _targets_cache = json.load(f)
    print("drug target file is loaded")
    return _targets_cache

def converter_func(model='recon3D'):
    global _converter_cache
    print("converter func file")
    if model not in _converter_cache:
        path = '/arf/home/acakmak/metabOmics-main/analysis/Data/Uniprot_Entrez_Converter.json'
        # if model == 'recon2':
        #     path = '/arf/home/acakmak/metabOmics-main/analysis/Data/uniprot_hgnc_converter.json'
        # elif model == 'recon3D':
        #     path = '/arf/home/acakmak/metabOmics-main/analysis/Data/Uniprot_Entrez_Converter.json'
        # elif model == 'recon301':
        #     path = '/arf/home/acakmak/metabOmics-main/analysis/Data/converter301.json'
        # else:
        #     raise ValueError(f"Unknown model: {model}")
        with open(path, 'r', encoding='utf-8') as f:
            _converter_cache[model] = json.load(f)
        print("convert func is loaded")
    return _converter_cache[model]

class DrugReactionAnalysis:
    def __init__(self, model='recon3D'):
        self.targets = drug_target_file()
        self.converter = converter_func(model=model)

    def drug_target(self, drug_id):
        # return self.convert(self.targets.get(drug_id, []))
        if(isinstance(drug_id, list)):
            all_targets = []
            for d in drug_id:
                all_targets.extend(self.convert(self.targets.get(d, [])))
            return list(set(all_targets))  # duplicate temizle (opsiyonel)

            # return self.convert(self.targets.get(drug_id[0], []))
        else:
            return self.convert(self.targets.get(drug_id, []))


    def convert(self, target):
        r = []
        for t in target:
            r.append(t)
            # if t in self.converter:
            #     r.append(self.converter[t])
        return r
