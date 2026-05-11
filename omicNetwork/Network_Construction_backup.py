import pandas as pd
import numpy as np
from cobra.io import load_json_model
from graph import Graph
import time
import json
import re

with open('Databases/ccdc_uniprot.json', 'r') as json_file:
    ccdc_uniprot = json.load(json_file)


def parse_gpr_expression(gpr_expression, ccdc_uniprot, modelREcon3d):
    # Extract OR conditions using regular expression
    or_conditions = re.split(r' or ', gpr_expression)

    # Split each condition into a list of genes
    gene_lists = []
    for condition in or_conditions:
        genes = condition.strip('()').split(" and ")
        temp = []
        for gene in genes:
            gene = gene.replace('(', '').replace(')', '')
            if 'ccds' in modelREcon3d.genes.get_by_id(gene).annotation.keys():
                for i in modelREcon3d.genes.get_by_id(gene).annotation['ccds']:
                    if i in ccdc_uniprot.keys():
                        temp.extend(ccdc_uniprot[i])
                        break
        gene_lists.append(temp)
    return gene_lists


if __name__ == '__main__':

    start = time.time()
    universal_graph = Graph()

    modelREcon3d = load_json_model('Databases/Recon3D.json')
    empty = 0
    unique_gene = set()
    nogene = []
    for r in modelREcon3d.reactions:
        if r.gene_reaction_rule != '':
            # try :
            universal_graph.add_vertex(r.id, label=[r.id], vert_info={
                'metabolites': [{str(metabolite): coefficient for metabolite, coefficient in r.metabolites.items()}],
                'gpr': parse_gpr_expression(str(r.gpr), ccdc_uniprot, modelREcon3d)}, omic_type='R')
            # get related genes
            for gen in r.genes:
                unique_gene.add(gen.name)
                if 'ccds' in gen.annotation.keys():
                    for i in gen.annotation['ccds']:
                        if i in ccdc_uniprot.keys():
                            label = ccdc_uniprot[i]
                            break
                elif gen.id in ccdc_uniprot.keys():
                    label = ccdc_uniprot[gen.id]
                else:
                    nogene.append(gen.name)
                universal_graph.add_vertex(label[0], label=[gen.name], vert_info={}, omic_type='gene')
                label_tx = label[0] + '_transcript'
                universal_graph.add_vertex(label_tx, label=[gen.name + '_transcript_x'], vert_info={},
                                           omic_type='transcript')
                universal_graph.add_edge(label[0], label_tx, int_info={'type': universal_graph.get_vertex(
                    label[0]).get_omic_type() + " - " + universal_graph.get_vertex(label_tx).get_omic_type(),
                                                                       'interaction': {0: 'transcribed_to'}})
                label_px = label[0] + '_protein'
                universal_graph.add_vertex(label_px, label=[gen.name + '_protein_x'], vert_info={},
                                           omic_type='protein')
                universal_graph.add_edge(label_tx, label_px, int_info={'type': universal_graph.get_vertex(
                    label_tx).get_omic_type() + " - " + universal_graph.get_vertex(label_px).get_omic_type(),
                                                                       'interaction': {0: 'translated_to'}})
                universal_graph.add_edge(label_px, r.id, int_info={'type': universal_graph.get_vertex(
                    label_px).get_omic_type() + " - " + universal_graph.get_vertex(r.id).get_omic_type(),
                                                                   'interaction': {0: 'catalyzes'}})

        else:
            empty += 1
    count = 0
    for i, v in universal_graph.get_vertices().items():
        if v.get_omic_type() == 'gene':
            count += 1
    print("The number of rows in recon3d: ", len(modelREcon3d.reactions))
    print("The number of reactions which is gene_reaction rule is empty : ", empty)
    print("Number of unique gene : ", len(unique_gene))
    print("Number of not found unprot id of gene is : ", set(nogene));
    print("Numer of vertex after Recon3d : ", len(universal_graph.get_vertices()))
    print("Number of edge after Recon3d : ", len(universal_graph.get_edges()))
    print("Number of gene after Recon3d : ", count)
    print("recon finish")

    # Adding TRRUST(TF-gene) database to network
    trrust_tfg = pd.read_csv('Databases/trrust_uniprot_human.tsv', sep='\t')
    count = 1
    error = 0
    for j in trrust_tfg.values:
        #try:
        label_tf = str(j[1])
        label_target = str(j[3])
        if universal_graph.add_vertex(label_tf, [j[0] + '_x'], vert_info={}, omic_type='gene', do=False):
            label_tf_px = str(j[1]) + '_protein'
            if universal_graph.add_vertex(label_target, [j[2]], vert_info ={}, omic_type='gene', do=False) :
                label_target_px = label_target + '_protein'
            else:
                universal_graph.add_vertex(label_target, [j[2]], vert_info={}, omic_type='gene')
                label_target_tx = label_target + '_transcript'
                universal_graph.add_vertex(label_target_tx, [j[2] + '_transcript_x'], vert_info={},
                                           omic_type='transcript')
                universal_graph.add_edge(label_target, label_target_tx, int_info={
                    'type': universal_graph.get_vertex(
                        label_target).get_omic_type() + " - " + universal_graph.get_vertex(
                        label_target_tx).get_omic_type(), 'interaction': {0: 'transcribed_to'}})
                label_target_px = label_target + '_protein'
                universal_graph.add_vertex(label_target_px, label=[j[2] + '_protein_x'], vert_info={},
                                           omic_type='protein')
                universal_graph.add_edge(label_target_tx, label_target_px, int_info={
                    'type': universal_graph.get_vertex(
                        label_target_tx).get_omic_type() + " - " + universal_graph.get_vertex(
                        label_target_px).get_omic_type(), 'interaction': {0: 'translated_to'}})

            universal_graph.add_edge(label_tf_px, label_target, int_info={'type': universal_graph.get_vertex(
                label_tf_px).get_omic_type() + " - " + universal_graph.get_vertex(label_target).get_omic_type(),
                                                                          'interaction': {0: j[4]}})
        elif universal_graph.add_vertex(label_target, [j[2]], vert_info ={}, omic_type='gene', do=False) :
            universal_graph.add_vertex(label_tf, [j[0] + '_x'], vert_info={}, omic_type='gene')
            label_tf_tx = str(j[1]) + '_transcript'
            universal_graph.add_vertex(label_tf_tx, [j[0] + '_transcript_x'], vert_info={},
                                       omic_type='transcript')  # TF : Transcriptional Factor
            universal_graph.add_edge(label_tf, label_tf_tx, int_info={
                'type': universal_graph.get_vertex(label_tf).get_omic_type() + " - " + universal_graph.get_vertex(
                    label_tf_tx).get_omic_type(), 'interaction': {0: 'transcribed_to'}})
            label_tf_px = str(j[1]) + '_protein'
            universal_graph.add_vertex(label_tf_px, label=[j[0] + '_protein'], vert_info={}, omic_type='TF')
            universal_graph.add_edge(label_tf_tx, label_tf_px, int_info={'type': universal_graph.get_vertex(
                label_tf_tx).get_omic_type() + " - " + universal_graph.get_vertex(label_tf_px).get_omic_type(),
                                                                         'interaction': {0: 'translated_to'}})
            universal_graph.add_edge(label_tf_px, label_target, int_info={'type': universal_graph.get_vertex(
                label_tf_px).get_omic_type() + " - " + universal_graph.get_vertex(label_target).get_omic_type(),
                                                                          'interaction': {0: j[4]}})
        #except Exception as e:
        #    error += 1
        #    print(f"Error processing {j}: {e}")
        #    continue

    count = 0
    for i, v in universal_graph.get_vertices().items():
        if v.get_omic_type() == 'gene':
            count += 1
    print("Number of error : ", error)
    print("the number of rows in TRRUST: ", len(trrust_tfg.values))
    print("Numer of vertex after TRRUST : ", len(universal_graph.get_vertices()))
    print("Number of edge after TRRUST : ", len(universal_graph.get_edges()))
    print("Number of gene after TRRUST : ", count)
    print("trrust finish")

    count = 1
    mirTarBase_v0 = pd.read_csv('Databases/mirtarbase_uniprot.tsv', sep='\t')
    mirTarBase_evidence = {}
    for row in mirTarBase_v0.values:
        if row[1] not in mirTarBase_evidence.keys():
            mirTarBase_evidence[row[1]] = {row[4]: row[6].split('//')}
        if row[4] not in mirTarBase_evidence[row[1]]:
            mirTarBase_evidence[row[1]].update({row[4]: row[6].split('//')})
        else:
            evid = re.split(r'//|;', row[6])  # row[6].split('//')
            for k in evid:
                if k not in mirTarBase_evidence[row[1]][row[4]]:
                    mirTarBase_evidence[row[1]][row[4]].append(k)

    # Initialize the list and set for storing data
    mirTarBase = []
    readed = set()
    strong_evid = {'Luciferase reporter assay', 'qRT-PCR', 'Western blot'}

    # Iterate through the DataFrame and calculate strongness
    for count, row in enumerate(mirTarBase_v0.itertuples(index=False), 1):
        miRNA, target_gene = row[1], row[4]

        if (miRNA, target_gene) not in readed:
            readed.add((miRNA, target_gene))

            # Calculate strongness based on evidence
            evidence_list = mirTarBase_evidence[miRNA][target_gene]
            strongness = sum(2 if evid in strong_evid else 1 for evid in evidence_list)

            # Append the row with strongness
            mirTarBase.append([row[0], miRNA, row[2], row[3], target_gene, row[5], evidence_list, strongness])

        # Print count every 1000 iterations
        if count % 10000 == 0:
            print(f"count: {count}")

    # Define column names
    columns = ['miRTarBase ID', 'miRNA', 'Species (miRNA)', 'Target Gene', 'Target Gene (Uniprot ID)',
               'Species (Target Gene)', 'Experiments', 'Evidence Strong']

    # Create DataFrame and save to CSV
    mirTarBase = pd.DataFrame(mirTarBase, columns=columns)
    mirTarBase.to_csv('mirTarBase_evidenceStrong.csv', index=False)
    error = 0
    for j in mirTarBase.values:
        try:
            label_target = j[4]
            if universal_graph.add_vertex(label_target, [j[3]], vert_info={}, omic_type='gene', do=False) :
                label_target_tr = label_target + '_transcript'
                universal_graph.add_vertex(j[1], label=[j[1]], vert_info={'int_id': j[0]}, omic_type='miRNA')
                universal_graph.add_edge(j[1], label_target_tr, weight= j[7], int_info={
                    'type': universal_graph.get_vertex(j[1]).get_omic_type() + " - " + universal_graph.get_vertex(
                        label_target_tr).get_omic_type(), 'interaction': {0: 'Repression'}})
        except Exception as e:
            error += 1
            # print(f"Error processing {j}: {e}")
            continue
        if count % 100000 == 0:
            print(count, " mirTarBase rows are done")
            print(error, ' error occured')
            # break
        count += 1
    count = 0
    for i, v in universal_graph.get_vertices().items():
        if v.get_omic_type() == 'gene':
            count += 1
    print("Number of error : ", error)
    print("the number of rows in mirTarBase: ", len(mirTarBase.values))
    print("Number of gene after mirTarBase : ", count)
    print("mirTarBase finish")

    print("Number of vertex : ", len(universal_graph.get_vertices()))
    print("Number of edge : ", len(universal_graph.get_edges()))

    universal_graph.save_to_json("Databases/universalGraph_new_evid.json")
    # universal_graph.save_to_json("toyExample/toyGraph.json")
    label_dict = {}
    for node in universal_graph.get_vertices():
        label_dict[universal_graph.get_vertex(node).get_label()[0]] = universal_graph.get_vertex(node).get_id()
    with open("Databases/labelGraph_new_evid.json", 'w') as json_file:
        json.dump(label_dict, json_file, indent=4)
    end = time.time()
    print(f"Elapsed time : ", round((end - start) / 60.0, 2), " minutes")

    # write network information to the file
    info = "Number of vertex : " + str(len(universal_graph.get_vertices())) + "\nNumber of edge : " + str(
        len(universal_graph.get_edges())) + f"\nElapsed time : " + str(round((end - start) / 60.0, 2)) + " minutes"
    # json_file_path = 'toyExample/toyDataset/toy_networkInfo.txt'
    json_file_path = 'Databases/universal_networkInfo_new_evid.txt'
    f = open(json_file_path, "w")
    f.write(info)
