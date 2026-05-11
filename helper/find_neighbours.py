import os 
import json
import json
from omicNetwork.graph import Graph
import pandas as pd

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

def create_graph():
        try:
            with open(
                # f"{BASE_DIR}/../omicNetwork/Databases/universalGraph_with_omniPath_enh_prom_Filtered.json",
                f"{BASE_DIR}/../omicNetwork/Databases/universalGraph_new.json",
                "r",
                encoding="utf-8",
            ) as file:
                data = json.load(file)
        except Exception as e:
            print(f"Failed to load universalGraph_new.json: {e}")
        G = Graph()
        # with open('/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/labelGraph_new.json', 'r') as json_file:
        #     label_graph = json.load(json_file)
        # with open('../omicNetwork/Databases/labelGraph_new.json', 'r') as json_file:
        #    label_graph = json.load(json_file)
        with open(
            f"{BASE_DIR}/../omicNetwork/name_mapping_uniprot/uniprot_synonym_mapping.json",
            "r",
            encoding="utf-8",
        ) as f:
            synonym_mapping_dict = json.load(f)

        for vertex in data["vertices"]:
            G.add_vertex(
                vertex,
                label=data["vertices"][vertex]["label"],
                vert_info=data["vertices"][vertex]["vert_info"],
                omic_type=data["vertices"][vertex]["omic_type"],
            )
        for edge in data["edges"]:
            G.add_edge(
                start_id=edge["start_vertex"],
                end_id=edge["end_vertex"],
                int_info=edge["int_info"],
            )

        return G

def read_drug_targets():
    with open(f'{BASE_DIR}/../analysis/Data/drug_target_UniprotID_all.json', 'r', encoding='utf-8') as f:
        return json.load(f)
            
def converter_func(model='recon3D'):
    path = f'{BASE_DIR}/../analysis/Data/Uniprot_Entrez_Converter.json'
    with open(path, 'r', encoding='utf-8') as f:
        return json.load(f)
        
def convert(target):
    r = []
    for t in target:
        r.append(t)
        # if t in converter:
        #     r.append(converter[t])
    return r


def drug_target(drug_id, targets):
    if(isinstance(drug_id, list)):
        all_targets = []
        for d in drug_id:
            all_targets.extend(convert(targets.get(d, [])))
        return list(set(all_targets))  # duplicate temizle (opsiyonel)

        # return convert(targets.get(drug_id, []))
        # converted_targets = []
        # for drug_id_elem in drug_id:
        #     converted_targets.append(targets.get(drug_id_elem, []))
        # return converted_targets
    else:
        return convert(targets.get(drug_id, []))
        

def find_neighbors_and_save(drug_id = "DB00002"):
        
    converter = converter_func()
    targets = read_drug_targets()

    

    def blocking_target_genes_of_drugs_three(drug_targets, network_graph):
        blocked_genes = set(drug_targets)
        blocked_transcripts = set()
        blocked_proteins = set()
        blocked_reactions = set()
        blocked_protein_complexes = set()
        changed = True

        while changed:
            changed = False

            # --- 1. Gene -> Transcript -> Protein ---
            for gene_id in list(blocked_genes):
                gene_vertex = network_graph.get_vertex(gene_id)
                if not gene_vertex:
                    continue

                # Gene → Transcript
                for edge in gene_vertex.get_outbound_edges_by_omic_type("transcript"):
                    transcript = edge.get_end_vertex()
                    if transcript not in blocked_transcripts:
                        blocked_transcripts.add(transcript)
                        changed = True

                    # Transcript → Protein
                    for edge2 in transcript.get_outbound_edges_by_omic_type("protein"):
                        protein = edge2.get_end_vertex()
                        if protein not in blocked_proteins:
                            blocked_proteins.add(protein)
                            changed = True

            # # --- 2. Protein-Protein Interactions (PPI) ---
            # for protein in list(blocked_proteins):
            #     ppi_edges = set(protein.get_outbound_edges_by_omic_type("protein", ["Activation"])) | \
            #                 set(protein.get_inbound_edges_by_omic_type("protein", ["Activation"]))

            #     for edge in ppi_edges:
            #         target_protein = edge.get_end_vertex()
            #         if target_protein not in blocked_proteins:
            #             blocked_proteins.add(target_protein)
            #             changed = True

            # # --- 2. Protein-Protein Complex Interactions (PPI) ---
            # for protein in list(blocked_proteins):
            #     ppi_edges = set(protein.get_outbound_edges_by_omic_type("protein_complex", ["part_of"])) | \
            #                 set(protein.get_inbound_edges_by_omic_type("protein_complex", ["part_of"]))

            #     for edge in ppi_edges:
            #         target_protein = edge.get_end_vertex()
            #         if target_protein not in blocked_proteins:
            #             blocked_proteins.add(target_protein)
            #             changed = True
            
            for protein in list(blocked_proteins):
                ppi_edges = set(protein.get_outbound_edges_by_omic_type("protein_complex", ["part_of"])) 
                # | \
                            # set(protein.get_inbound_edges_by_omic_type("protein_complex", ["part_of"]))
                for edge in ppi_edges:
                    target_protein = edge.get_end_vertex()
                    # print(target_protein.get_id())
                    if target_protein not in blocked_protein_complexes:
                        blocked_protein_complexes.add(target_protein)
                        changed = True

            for protein_complex in list(blocked_protein_complexes):
                # ppi_edges = set(protein_complex.get_outbound_edges_by_omic_type("protein", ["Activation", "Repression"])) | \
                #             set(protein_complex.get_inbound_edges_by_omic_type("protein", ["Activation", "Repression"]))
                ppi_edges = set(protein_complex.get_outbound_edges_by_omic_type("protein", ["Activation", "Repression"]))
                for edge in ppi_edges:
                    target_protein = edge.get_end_vertex()
                    # print(target_protein.get_id())
                    if target_protein not in blocked_proteins:
                        blocked_proteins.add(target_protein)
                        changed = True

            # --- 3. Protein → Transcript (reverse propagation) ---
            # for protein in list(blocked_proteins):
            #     for edge in protein.get_inbound_edges_by_omic_type("protein"):
            #         # Eğer PPI ile bloklanan protein, başka transcriptlere bağlıysa onları kontrol et
            #         transcript = edge.get_start_vertex()
            #         if transcript not in blocked_transcripts:
            #             blocked_transcripts.add(transcript)
            #             changed = True

            #     for edge in protein.get_outbound_edges_by_omic_type("protein"):
            #         transcript = edge.get_end_vertex()
            #         if transcript not in blocked_transcripts:
            #             blocked_transcripts.add(transcript)
            #             changed = True

            # # --- 4. Transcript → Gene (reverse propagation) ---
            # for transcript in list(blocked_transcripts):
            #     for edge in transcript.get_inbound_edges_by_omic_type("gene"):
            #         gene = edge.get_start_vertex()
            #         if gene.get_id() not in blocked_genes:
            #             blocked_genes.add(gene.get_id())
            #             changed = True

        # --- 5. Reaction bloklama (GPR) ---
        # blocked_protein_ids = {p.get_id().split('_')[0] for p in blocked_proteins}
        blocked_protein_ids = {p.get_id().split('_')[0] if p.get_omic_type() != "protein_complex" else p.get_id() for p in blocked_proteins}
        for reaction in network_graph.get_vertices_by_omic_type("R"):
            gpr = reaction.get_vert_info().get("gpr", [])
            if not gpr:
                continue

            blocked = False
            for and_group in gpr:
                if not and_group:  # boşsa atla
                    continue
                if all(protein in blocked_protein_ids for protein in and_group):
                    blocked = True
                    break

            if blocked:
                blocked_reactions.add(reaction)

        return blocked_genes, blocked_proteins, blocked_reactions



    drugs_df = pd.read_csv(f"{BASE_DIR}/../omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
    drugs = list(drugs_df["DrugBank ID"].unique())
    coad_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("colorectal", case=False, na=False)]

    results = []
    all_blocked_reactions = set()

    # for drug_id in coad_drugs_df['DrugBank ID'].unique(): 
    drug_targets = drug_target(drug_id, targets)
    # drug_targets = drug_target("DB00783")
    # drug_targets = drug_target(list(["DB00539"])) # DB00072, DB00112, DB00539, DB00990, DB01101, DB01217tru, DB00783
    # drug_targets_two = drug_target("DB01217") # DB00072, DB00112

    graph = create_graph()

    blocked_genes, blocked_proteins, blocked_reactions = blocking_target_genes_of_drugs_three(drug_targets, graph)

    for blocked_reaction in blocked_reactions:
        all_blocked_reactions.add(blocked_reaction.get_id())

   
    G = create_graph()

    all_neighbors = set()

    # flat_blocked = [met for sublist in all_blocked_reactions for met in sublist]

    for met in all_blocked_reactions:
        result = G.get_neighbors_2hop(met)

        print("\nInactive:", met)
        print("1-hop neighbors:", result["1_hop"])
        print("2-hop neighbors:", result["2_hop"])

        # Komşuları sete ekle
        all_neighbors.update([met])
        # all_neighbors.update(result["1_hop"])
        # all_neighbors.update(result["2_hop"])

    print("All neighbors: ", all_neighbors)
    rows = []

    for node_id in all_neighbors:
        v = G.get_vertex(node_id)
        if v is None:
            continue

        rows.append({
            "vertex_id": node_id,
            "label": v.get_label()[0] if v.get_label() else None,
            "omic_type": v.get_omic_type()
        })

    df_neighbors = pd.DataFrame(rows)

    # neighbors_list = (list(all_neighbors)) 
    # df_neighbors = pd.DataFrame({"All_Neighbor": neighbors_list})
    # df_neighbors.to_csv(f"{BASE_DIR}/../test_{drug_id}.csv", index=False)

    # df_neighbors.to_csv(f"{BASE_DIR}/../coad_cancer_neighbors_0_radius_{drug_id}.csv", index=False)

    return df_neighbors, drug_targets, {p.get_id().split('_')[0] if p.get_omic_type() != "protein_complex" else p.get_id() for p in blocked_proteins}




def find_neighbors_and_save_new(drug_id = "DB00002", threshold=-0.1, write_threshold_values=False):
    def build_drug_initial_nodes(drug_targets, graph, strength=-1.0):
        initial_active_nodes = {}

        for gene in drug_targets:
            for suffix in ["_transcript", "_transcript_x", "_protein", "_protein_x"]:
                node_id = gene + suffix
                if node_id in graph.get_vertices():
                    initial_active_nodes[node_id] = strength

        return initial_active_nodes
    
    targets = read_drug_targets()

    drug_targets = drug_target("DB00002", targets)

    graph = create_graph()

    initial_nodes = build_drug_initial_nodes(drug_targets, graph)

    # def linear_threshold_model(graph1, initial_active_nodes, iterations=100, k=0.0005):
    #     active_dict = initial_active_nodes
    #     active_nodes = set(initial_active_nodes.keys())
    #     reactions = []
    #     for i in active_dict:
    #         graph1.get_vertex(i).set_vert_info({'value': active_dict[i]})
    #     new_nodes_activated = True
    #     iters = 0

    #     while new_nodes_activated and iters < iterations:

    #         new_nodes_activated = False
    #         iters += 1
    #         activated = {}
    #         for node in list(graph1.get_vertices()):
    #             if node not in active_nodes:
    #                 neighbors = set(i.get_start_vertex().get_id() for i in graph1.get_vertex(node).get_inbound_edges())
    #                 activated_neighbors = neighbors.intersection(active_nodes)

    #                 if len(activated_neighbors) > 0:
    #                     if graph1.get_vertex(node).get_omic_type() == 'R':
    #                         reactions.append(node)

    #                     val_act = 0.0
    #                     for edge in graph1.get_vertex(node).get_inbound_edges():
    #                         src = edge.get_start_vertex()
    #                         if src.get_id() in activated_neighbors:
    #                             interaction = edge.get_int_info()["interaction"]["0"]

    #                             sign = -1 if interaction == 'Repression' else 1
    #                             weight = edge.get_int_info().get("weight", 1.0)

    #                             val_act += sign * weight * src.get_vert_info()['value']

                        
    #                     # val_act = 0
    #                     # for edge in graph1.get_vertex(node).get_edges():
    #                     #     if edge.get_start_vertex().get_id() in activated_neighbors:
                                
    #                     #         if edge.get_int_info()["interaction"]["0"] == 'Repression':
    #                     #             val_act -= edge.get_start_vertex().get_vert_info()['value']
    #                     #         else:
    #                     #             val_act += edge.get_start_vertex().get_vert_info()['value']
    #                     # if val_act <= node_threshold[node]:
    #                     activated[node] = val_act

    #                     # activated[node] = val_act
    #                     graph1.get_vertex(node).set_vert_info({'value': val_act})
    #                     new_nodes_activated = True
    #         active_dict.update(activated)
    #         active_nodes.update(activated.keys())
    #     print("number of iteration in diffusion process : ", iters)
    #     return graph1, active_dict, reactions
    
    # def linear_threshold_model(
    #     graph,
    #     initial_active_nodes,
    #     iterations=100,
    #     node_threshold=-0.3
    # ):
    #     active_nodes = set(initial_active_nodes.keys())
    #     active_dict = dict(initial_active_nodes)
    #     reactions = []

    #     # initialize
    #     for n, v in active_dict.items():
    #         graph.get_vertex(n).set_vert_info({"value": v})

    #     for it in range(iterations):
    #         newly_activated = {}

    #         for node_id in graph.get_vertices():
    #             if node_id in active_nodes:
    #                 continue

    #             vertex = graph.get_vertex(node_id)
    #             total_signal = 0.0

    #             for edge in vertex.get_inbound_edges():
    #                 src = edge.get_start_vertex()
    #                 if src.get_id() not in active_nodes:
    #                     continue

    #                 interaction = edge.get_int_info()["interaction"]["0"]
    #                 sign = -1 if interaction == "Repression" else 1
    #                 weight = edge.get_int_info().get("weight", 1.0)

    #                 total_signal += sign * weight * src.get_vert_info()["value"]

    #             # 🔴 KRİTİK KARAR NOKTASI
    #             if total_signal <= node_threshold:
    #                 newly_activated[node_id] = total_signal
    #                 vertex.set_vert_info({"value": total_signal})

    #                 if vertex.get_omic_type() == "R":
    #                     reactions.append(node_id)

    #         if not newly_activated:
    #             break

    #         active_dict.update(newly_activated)
    #         active_nodes.update(newly_activated.keys())

    #     print("Iterations:", it + 1)
    #     return graph, active_dict, reactions

    # def linear_threshold_model(graph1, initial_active_nodes, iterations=100, k=0.0005):
    #     active_dict = initial_active_nodes
    #     active_nodes = set(initial_active_nodes.keys())
    #     reactions = []
    #     for i in active_dict:
    #         graph1.get_vertex(i).set_vert_info({'value': active_dict[i]})
    #     new_nodes_activated = True
    #     iters = 0

    #     while new_nodes_activated and iters < iterations:

    #         new_nodes_activated = False
    #         iters += 1
    #         activated = {}
    #         for node in list(graph1.get_vertices()):
    #             if node not in active_nodes:
    #                 neighbors = set(i.get_start_vertex().get_id() for i in graph1.get_vertex(node).get_inbound_edges())
    #                 activated_neighbors = neighbors.intersection(active_nodes)

    #                 if len(activated_neighbors) > 0:
    #                     if graph1.get_vertex(node).get_omic_type() == 'R':
    #                         reactions.append(node)

    #                     val_act = 0
    #                     for edge in graph1.get_vertex(node).get_edges():
    #                         if edge.get_start_vertex().get_id() in activated_neighbors:
    #                             if edge.get_int_info()["interaction"]["0"] == 'Repression':
    #                                 val_act -= edge.get_start_vertex().get_vert_info()['value']
    #                             else :
    #                                 val_act += edge.get_start_vertex().get_vert_info()['value']
    #                     activated[node] = val_act
    #                     graph1.get_vertex(node).set_vert_info({'value': val_act})
    #                     new_nodes_activated = True
    #         active_dict.update(activated)
    #         active_nodes.update(activated.keys())
    #     print("number of iteration in diffusion process : ", iters)
    #     return graph1, active_dict, reactions

    from collections import deque

    from collections import deque

    def collect_reactions_from_targets_biological(
        graph,
        initial_active_nodes,
        allowed_edge_types=None
    ):
        if allowed_edge_types is None:
            allowed_edge_types = {
                "Activation",
                "Repression",
                "translated_to",
                "transcribed_to",
                "part_of",
                "catalyzes",
                "catalyzed_by",
                "has_part"
            }

        visited = set()
        reactions = set()

        queue = deque(initial_active_nodes)

        while queue:
            node_id = queue.popleft()

            if node_id in visited:
                continue

            visited.add(node_id)

            vertex = graph.get_vertex(node_id)
            if vertex is None:
                continue

            # 🎯 Reaction’a ulaştık
            if vertex.get_omic_type() == "R":
                reactions.add(node_id)
                continue

            # 🔁 OUTBOUND EDGES
            for edge in vertex.get_outbound_edges():
                interaction = edge.get_int_info()["interaction"]["0"]
                if interaction not in allowed_edge_types:
                    continue
                nxt = edge.get_end_vertex().get_id()
                if nxt not in visited:
                    queue.append(nxt)

            # 🔁 INBOUND EDGES (💥 KRİTİK)
            for edge in vertex.get_inbound_edges():
                interaction = edge.get_int_info()["interaction"]["0"]
                if interaction not in allowed_edge_types:
                    continue
                src = edge.get_start_vertex().get_id()
                if src not in visited:
                    queue.append(src)

        return reactions, visited



    def linear_threshold_model(graph1, initial_active_nodes, iterations=1000, k=0.0005):
        active_dict = initial_active_nodes
        active_nodes = set(initial_active_nodes.keys())
        reactions = []
        for i in active_dict:
            graph1.get_vertex(i).set_vert_info({'value': active_dict[i]})
        new_nodes_activated = True
        iters = 0

        while new_nodes_activated and iters < iterations:

            new_nodes_activated = False
            iters += 1
            activated = {}
            for node in list(graph1.get_vertices()):
                if node not in active_nodes:
                    neighbors = set(i.get_start_vertex().get_id() for i in graph1.get_vertex(node).get_inbound_edges())
                    activated_neighbors = neighbors.intersection(active_nodes)
                    if len(activated_neighbors) > 0:
                        if graph1.get_vertex(node).get_omic_type() == 'R':
                            reactions.append(node)
                            continue
                        val_act = 0
                        val_translated = 0
                        val_part_of = []
                        for edge in graph1.get_vertex(node).get_edges():
                            if edge.get_start_vertex().get_id() in activated_neighbors:
                                if edge.get_int_info()["interaction"]["0"] == 'Repression':
                                    val_act -= edge.get_start_vertex().get_vert_info()['value']
                                elif edge.get_int_info()["interaction"]["0"] == 'Activation' :
                                    val_act += edge.get_start_vertex().get_vert_info()['value']
                                elif edge.get_int_info()["interaction"]["0"] in ['translated_to', 'transcribed_to'] :
                                    val_translated = edge.get_start_vertex().get_vert_info()['value']
                                elif edge.get_int_info()["interaction"]["0"] == 'part_of':
                                    val_part_of.append(edge.get_start_vertex().get_vert_info()['value'])

                        values_to_min = [v for v in (val_act if val_act else None,
                                                        val_translated if val_translated else None)
                                                        if v is not None] + val_part_of
                        if not values_to_min:
                            print(f"values_to_min is empty {values_to_min} for node {node}")
                            continue
                        activated[node] = min(values_to_min)
                        graph1.get_vertex(node).set_vert_info({'value': activated[node]})
                        new_nodes_activated = True
            active_dict.update(activated)
            active_nodes.update(activated.keys())
        print("number of iteration in diffusion process : ", iters)
        return graph1, active_dict, reactions
    
    # def get_blocked_reactions_from_diffusion(active_node, reactions, threshold=-0.1):
    #     blocked = set()

    #     for r in reactions:
    #         val = active_node.get(r, 0)
    #         print(val)
    #         if val <= threshold:
    #             blocked.add(r)

    #     return blocked
    def get_blocked_reactions_from_diffusion(active_node, reactions, threshold=-0.1):
        blocked = set()
        reaction_rows = []

        for r in reactions:
            val = active_node.get(r, 0)

            reaction_rows.append({
                "reaction_id": r,
                "value": val,
                "threshold": threshold,
                "blocked": val <= threshold
            })

            if val <= threshold:
                blocked.add(r)

        return blocked, pd.DataFrame(reaction_rows)

    
    # reactions, visited = collect_reactions_from_targets_biological(graph, initial_nodes)
    # return reactions, visited
    graph1, active_dict, reactions = linear_threshold_model(graph, initial_nodes)

    blocked, df_reaction_values = get_blocked_reactions_from_diffusion(
        active_dict,
        reactions,
        threshold=threshold
    )

    reaction_out_path = f"{BASE_DIR}/../reaction_diffusion_values_{drug_id}_threshold_{threshold}.csv"
    df_reaction_values.to_csv(reaction_out_path, index=False)

    rows = []

    G = create_graph()

    for node_id in blocked:
        v = G.get_vertex(node_id)
        if v is None:
            continue

        rows.append({
            "vertex_id": node_id,
            "label": v.get_label()[0] if v.get_label() else None,
            "omic_type": v.get_omic_type()
        })

    df_neighbors = pd.DataFrame(rows)

    df_neighbors.to_csv(f"{BASE_DIR}/../coad_cancer_neighbors_0_radius_{drug_id}_new.csv", index=False)

    return df_neighbors, active_dict



import numpy as np 

def find_neighbors_and_save_random_walk(drug_id = "DB00002", threshold=-0.0001):

    import json
    from omicNetwork.graph import Graph
    import pandas as pd

    def create_graph():
        try:
            with open(
                f"../omicNetwork/Databases/universalGraph_new.json",
                "r",
                encoding="utf-8",
            ) as file:
                data = json.load(file)
        except Exception as e:
            print(f"Failed to load universalGraph_new.json: {e}")
        G = Graph()
        with open(
            f"../omicNetwork/name_mapping_uniprot/uniprot_synonym_mapping.json",
            "r",
            encoding="utf-8",
        ) as f:
            synonym_mapping_dict = json.load(f)

        for vertex in data["vertices"]:
            G.add_vertex(
                vertex,
                label=data["vertices"][vertex]["label"],
                vert_info=data["vertices"][vertex]["vert_info"],
                omic_type=data["vertices"][vertex]["omic_type"],
            )
        for edge in data["edges"]:
            G.add_edge(
                start_id=edge["start_vertex"],
                end_id=edge["end_vertex"],
                int_info=edge["int_info"],
            )

        return G
    
    def read_drug_targets():
        with open(f'../analysis/Data/drug_target_UniprotID_all.json', 'r', encoding='utf-8') as f:
            return json.load(f)
            
    def converter_func(model='recon3D'):
        path = f'../analysis/Data/Uniprot_Entrez_Converter.json'
        with open(path, 'r', encoding='utf-8') as f:
            return json.load(f)
        
    converter = converter_func()
    targets = read_drug_targets()

    def convert(target):
        r = []
        for t in target:
            r.append(t)
        return r


    def drug_target(drug_id):
        if(isinstance(drug_id, list)):
            return convert(targets.get(drug_id[0], []))
            converted_targets = []
            for drug_id_elem in drug_id:
                converted_targets.append(targets.get(drug_id_elem, []))
            return converted_targets
        else:
            return convert(targets.get(drug_id, []))
        

    import numpy as np

    def random_walk_diffusion(
        graph,
        initial_nodes,
        restart_prob=0.4,
        max_iter=100,
        tol=1e-6
    ):
        """
        Random Walk with Restart diffusion on omics graph.

        Parameters
        ----------
        graph : Graph
            omicNetwork Graph object
        initial_nodes : dict
            {node_id: initial_value} (drug targets → -1)
        restart_prob : float
            restart probability (0.3–0.5 ideal)
        max_iter : int
            maximum iterations
        tol : float
            convergence tolerance

        Returns
        -------
        scores : dict
            node_id → diffusion score
        """

        nodes = list(graph.get_vertices().keys())
        idx = {n: i for i, n in enumerate(nodes)}
        n = len(nodes)

        # --- initial vectors ---
        v0 = np.zeros(n)
        for node, val in initial_nodes.items():
            if node in idx:
                v0[idx[node]] = val

        v = v0.copy()

        # --- precompute outgoing degrees ---
        out_deg = np.zeros(n)
        for u in nodes:
            i = idx[u]
            out_deg[i] = len(graph.get_vertex(u).get_outbound_edges())
            if out_deg[i] == 0:
                out_deg[i] = 1  # avoid division by zero

        # --- iteration ---
        for _ in range(max_iter):
            v_new = restart_prob * v0

            for u in nodes:
                u_idx = idx[u]
                u_val = v[u_idx]

                if abs(u_val) < 1e-12:
                    continue

                for edge in graph.get_vertex(u).get_outbound_edges():
                    v_id = edge.get_end_vertex().get_id()
                    if v_id not in idx:
                        continue

                    v_idx = idx[v_id]

                    interaction = edge.get_int_info()["interaction"]["0"]
                    sign = -1 if interaction == "Repression" else 1
                    weight = edge.get_int_info().get("weight", 1.0)

                    v_new[v_idx] += (
                        (1 - restart_prob)
                        * sign
                        * weight
                        * u_val
                        / out_deg[u_idx]
                    )

            if np.linalg.norm(v_new - v, ord=1) < tol:
                break

            v = v_new

        return {node: float(v[idx[node]]) for node in nodes}

   



    drugs_df = pd.read_csv(f"../omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
    drugs = list(drugs_df["DrugBank ID"].unique())
    coad_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("colorectal", case=False, na=False)]


    drug_targets = drug_target(drug_id)
    print("drug_targets: ", drug_targets)
    graph = create_graph()


    def build_drug_initial_nodes(drug_targets, graph, strength=-1.0):
        initial_active_nodes = {}

        for gene in drug_targets:
            for suffix in ["_transcript", "_transcript_x", "_protein", "_protein_x"]:
                node_id = gene + suffix
                if node_id in graph.get_vertices():
                    initial_active_nodes[node_id] = strength  # INHIBITION

        return initial_active_nodes
    
    import numpy as np

    import pandas as pd

    def get_blocked_reactions(
        scores,
        graph,
        threshold=threshold   # örn: -0.001
    ):
        blocked = [
            {
                "vertex_id": v,
                "label": graph.get_vertex(v).get_label()[0] if graph.get_vertex(v).get_label() else None,
                "omic_type": graph.get_vertex(v).get_omic_type()
            }
            for v in scores
            if graph.get_vertex(v).get_omic_type() == "R"
            and scores[v] <= threshold
        ]

        blocked_df = pd.DataFrame(blocked)

        return blocked_df



    initial_nodes = build_drug_initial_nodes(drug_targets, graph)
    
    scores = random_walk_diffusion(graph, initial_nodes)

    vals = np.array(list(scores.values()))
    scores_norm = {
        k: v / np.max(np.abs(vals))
        for k, v in scores.items()
    }

    blocked_reactions = get_blocked_reactions(scores_norm, graph)
    # return blocked_reactions, drug_targets
   


    blocked_reactions.to_csv(f"{BASE_DIR}/../coad_cancer_neighbors_0_radius_{drug_id}_random_walk.csv", index=False)

    return blocked_reactions, scores_norm
    
        









def find_neighbors_and_save_influence_flow_diffusion(drug_id = "DB00002", threshold=-0.0001, percentile=5 ):

    import json
    from omicNetwork.graph import Graph
    import pandas as pd

    def create_graph():
        try:
            with open(
                f"../omicNetwork/Databases/universalGraph_new.json",
                "r",
                encoding="utf-8",
            ) as file:
                data = json.load(file)
        except Exception as e:
            print(f"Failed to load universalGraph_new.json: {e}")
        G = Graph()
        with open(
            f"../omicNetwork/name_mapping_uniprot/uniprot_synonym_mapping.json",
            "r",
            encoding="utf-8",
        ) as f:
            synonym_mapping_dict = json.load(f)

        for vertex in data["vertices"]:
            G.add_vertex(
                vertex,
                label=data["vertices"][vertex]["label"],
                vert_info=data["vertices"][vertex]["vert_info"],
                omic_type=data["vertices"][vertex]["omic_type"],
            )
        for edge in data["edges"]:
            G.add_edge(
                start_id=edge["start_vertex"],
                end_id=edge["end_vertex"],
                int_info=edge["int_info"],
            )

        return G
    
    def read_drug_targets():
        with open(f'../analysis/Data/drug_target_UniprotID_all.json', 'r', encoding='utf-8') as f:
            return json.load(f)
            
    def converter_func(model='recon3D'):
        path = f'../analysis/Data/Uniprot_Entrez_Converter.json'
        with open(path, 'r', encoding='utf-8') as f:
            return json.load(f)
        
    converter = converter_func()
    targets = read_drug_targets()

    def convert(target):
        r = []
        for t in target:
            r.append(t)
        return r


    def drug_target(drug_id):
        if(isinstance(drug_id, list)):
            return convert(targets.get(drug_id[0], []))
            converted_targets = []
            for drug_id_elem in drug_id:
                converted_targets.append(targets.get(drug_id_elem, []))
            return converted_targets
        else:
            return convert(targets.get(drug_id, []))
        

    import numpy as np

    def influence_flow_diffusion(
        graph,
        initial_nodes,
        decay=0.85,
        max_iter=50,
        tol=1e-6
    ):
        """
        Network / Influence Flow diffusion on omics graph

        Parameters
        ----------
        graph : Graph
            omicNetwork Graph object
        initial_nodes : dict
            {node_id: initial_flow}  (drug targets → -1 or +1)
        decay : float
            flow decay factor (0.7–0.9 ideal)
        max_iter : int
            max propagation steps
        tol : float
            convergence threshold

        Returns
        -------
        influence_scores : dict
            node_id → influence score
        """

        from collections import defaultdict

        nodes = list(graph.get_vertices().keys())

        # Total accumulated influence
        influence = defaultdict(float)

        # Current flowing signal
        current_flow = defaultdict(float)

        # Initialize sources
        for node, val in initial_nodes.items():
            if node in graph.get_vertices():
                current_flow[node] = val

        for _ in range(max_iter):
            next_flow = defaultdict(float)
            total_flow = 0.0

            for u, flow in current_flow.items():
                if abs(flow) < tol:
                    continue

                influence[u] += flow

                vertex = graph.get_vertex(u)
                out_edges = vertex.get_outbound_edges()

                if not out_edges:
                    continue

                # total outgoing weight
                total_weight = 0.0
                edge_info = []

                for edge in out_edges:
                    interaction = edge.get_int_info()["interaction"]["0"]
                    sign = -1 if interaction == "Repression" else 1
                    weight = edge.get_int_info().get("weight", 1.0)
                    edge_info.append((edge, sign, weight))
                    total_weight += weight

                if total_weight == 0:
                    continue

                for edge, sign, weight in edge_info:
                    v = edge.get_end_vertex().get_id()
                    propagated = decay * flow * sign * (weight / total_weight)
                    next_flow[v] += propagated
                    total_flow += abs(propagated)

            if total_flow < tol:
                break

            current_flow = next_flow

        return dict(influence)


    drugs_df = pd.read_csv(f"../omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
    drugs = list(drugs_df["DrugBank ID"].unique())
    coad_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("colorectal", case=False, na=False)]


    drug_targets = drug_target(drug_id)
    print("drug_targets: ", drug_targets)
    graph = create_graph()


    def build_drug_initial_nodes(drug_targets, graph, strength=-1.0):
        initial_active_nodes = {}

        for gene in drug_targets:
            for suffix in ["_transcript", "_transcript_x", "_protein", "_protein_x"]:
                node_id = gene + suffix
                if node_id in graph.get_vertices():
                    initial_active_nodes[node_id] = strength  # INHIBITION

        return initial_active_nodes
    
    import numpy as np

    import pandas as pd

    def get_blocked_reactions(
        scores,
        graph,
        threshold=threshold  # örn: -0.001
    ):
        blocked = [
            {
                "vertex_id": v,
                "label": graph.get_vertex(v).get_label()[0] if graph.get_vertex(v).get_label() else None,
                "omic_type": graph.get_vertex(v).get_omic_type()
            }
            for v in scores
            if graph.get_vertex(v).get_omic_type() == "R"
            and scores[v] <= threshold
        ]

        blocked_df = pd.DataFrame(blocked)

        return blocked_df



    initial_nodes = build_drug_initial_nodes(drug_targets, graph)
    
    scores = influence_flow_diffusion(graph, initial_nodes, decay=0.85)

    vals = np.array(list(scores.values()))
    scores_norm = {
        k: v / np.max(np.abs(vals))
        for k, v in scores.items()
    }

    # blocked_reactions = get_blocked_reactions(scores_norm, graph)
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import seaborn as sns

    def get_blocked_reactions_statistical(scores_norm, graph, percentile=percentile):
        """
        Sabit threshold yerine en çok etkilenen alt %percentile'lık dilimi bulur.
        """
        # 1. Sadece Reaksiyon (R) düğümlerinin skorlarını filtrele
        reaction_scores = {
            node_id: score for node_id, score in scores_norm.items() 
            if graph.get_vertex(node_id).get_omic_type() == "R"
        }
        
        if not reaction_scores:
            print("Uyarı: Hiç reaksiyon düğümü bulunamadı.")
            return pd.DataFrame(), None

        # Skorları bir listeye al ve sırala
        scores_list = list(reaction_scores.values())
        
        # 2. Dinamik Threshold Belirleme (Örn: En düşük %5'lik dilim)
        # İnhibisyon (-1) çalıştığımız için en küçük değerler en çok etkilenenlerdir.
        dynamic_threshold = np.percentile(scores_list, percentile)
        
        print(f"İstatistiksel Threshold ({percentile}. persentil): {dynamic_threshold:.6f}")

        # 3. Threshold'un altında kalanları filtrele
        blocked = [
            {
                "vertex_id": v,
                "label": graph.get_vertex(v).get_label()[0] if graph.get_vertex(v).get_label() else None,
                "omic_type": graph.get_vertex(v).get_omic_type(),
                "score": score
            }
            for v, score in reaction_scores.items()
            if score <= dynamic_threshold
        ]

        blocked_df = pd.DataFrame(blocked)
        
        # Görselleştirme (Opsiyonel ama dağılımı görmek için önerilir)
        plt.figure(figsize=(10, 6))
        sns.histplot(scores_list, bins=50, kde=True, color='skyblue')
        plt.axvline(dynamic_threshold, color='red', linestyle='--', label=f'Threshold (%{percentile}): {dynamic_threshold:.4f}')
        plt.title("Reaksiyon Etki Skorları Dağılımı")
        plt.xlabel("Normalize Etki Skoru")
        plt.ylabel("Frekans")
        plt.legend()
        plt.show()

        return blocked_df, dynamic_threshold

    # Mevcut fonksiyonunun sonuna şu şekilde entegre edebilirsin:
    # blocked_reactions, final_threshold = get_blocked_reactions_statistical(scores_norm, graph, percentile=5)
        # return blocked_reactions, drug_targets
    return get_blocked_reactions_statistical(scores_norm, graph)


    blocked_reactions.to_csv(f"{BASE_DIR}/../coad_cancer_neighbors_0_radius_{drug_id}_random_walk.csv", index=False)

    return blocked_reactions, scores_norm

def get_reactions_from_drug(drug_id, graph=None, allowed_edge_types=None, max_depth=None, direction='both', exclude_ppi=False):
    """Return reactions reachable from a drug's targets with optional filters.

    Parameters
    ----------
    drug_id : str
        DrugBank ID (e.g. 'DB00002')
    graph : Graph or None
        If None the function loads the default universal graph via create_graph().
    allowed_edge_types : set or None
        Interaction types to follow (default matches collect_reactions_from_targets_biological).
    max_depth : int or None
        Maximum BFS depth (None = unlimited).
    direction : {'both','outbound','inbound'}
        Which edge directions to follow.
    exclude_ppi : bool
        If True, do not follow edges that are protein↔protein activations/repressions (PPIs).

    Returns
    -------
    reactions : set
        Set of reaction vertex ids (omic_type == 'R') reachable from drug targets.
    visited : set
        All visited node ids during the search.
    drug_targets : list
        Converted target gene ids for the given drug.
    """
    from collections import deque

    if allowed_edge_types is None:
        allowed_edge_types = {
            "Activation",
            "Repression",
            "translated_to",
            "transcribed_to",
            "part_of",
            "catalyzes",
            "catalyzed_by",
            "has_part",
        }

    # load targets and graph
    targets = read_drug_targets()
    drug_targets = drug_target(drug_id, targets)

    if graph is None:
        graph = create_graph()

    # build starting node ids from gene targets
    initial_nodes = []
    for gene in drug_targets:
        for suffix in ["_transcript", "_transcript_x", "_protein", "_protein_x"]:
            node_id = gene + suffix
            if node_id in graph.get_vertices():
                initial_nodes.append(node_id)

    # BFS with depth tracking
    visited = set()
    reactions = set()
    queue = deque((n, 0) for n in initial_nodes)

    while queue:
        node_id, depth = queue.popleft()
        if node_id in visited:
            continue
        visited.add(node_id)

        if max_depth is not None and depth > max_depth:
            continue

        vertex = graph.get_vertex(node_id)
        if vertex is None:
            continue

        if vertex.get_omic_type() == "R":
            reactions.add(node_id)
            continue

        def _should_follow(edge, is_outbound):
            try:
                interaction = edge.get_int_info()["interaction"]["0"]
            except Exception:
                return False
            if interaction not in allowed_edge_types:
                return False
            # exclude PPI: both endpoints are proteins and interaction is Activation/Repression
            if exclude_ppi and interaction in {"Activation", "Repression"}:
                other = edge.get_end_vertex() if is_outbound else edge.get_start_vertex()
                if vertex.get_omic_type() == "protein" and other.get_omic_type() == "protein":
                    return False
            return True

        # outbound
        if direction in ("both", "outbound"):
            for edge in vertex.get_outbound_edges():
                if not _should_follow(edge, True):
                    continue
                nxt = edge.get_end_vertex().get_id()
                if nxt not in visited:
                    queue.append((nxt, depth + 1))

        # inbound
        if direction in ("both", "inbound"):
            for edge in vertex.get_inbound_edges():
                if not _should_follow(edge, False):
                    continue
                src = edge.get_start_vertex().get_id()
                if src not in visited:
                    queue.append((src, depth + 1))

    return reactions, visited, drug_targets

def get_reachable_nodes_from_node(node_id, graph=None, max_depth=3, allowed_edge_types=None, direction='both', exclude_ppi=False, out_csv_path=None):
    """Debug helper: from a starting node, run BFS and collect reachable nodes.

    Parameters
    ----------
    node_id : str
        Starting vertex id in the graph.
    graph : Graph or None
        If None, loads default graph via create_graph().
    max_depth : int
        Maximum BFS depth (inclusive). Use None for unlimited.
    allowed_edge_types : set or None
        Interaction types to follow. None = follow all interactions.
    direction : {'both','outbound','inbound'}
        Which edge directions to follow.
    exclude_ppi : bool
        If True, skip Activation/Repression edges between two proteins.
    out_csv_path : str or None
        If provided, save results to this CSV path.

    Returns
    -------
    df : pandas.DataFrame
        DataFrame with columns: node_id, label, omic_type, depth, parent, via_interaction
    visited : set
        Set of visited node ids
    """
    from collections import deque
    import pandas as pd

    if allowed_edge_types is None:
        allowed_edge_types = None  # means allow all

    if graph is None:
        graph = create_graph()

    if node_id not in graph.get_vertices():
        raise ValueError(f"start node '{node_id}' not found in graph")

    visited = set()
    rows = []

    queue = deque([(node_id, 0, None, None)])  # (node, depth, parent, via_interaction)

    while queue:
        cur, depth, parent, via = queue.popleft()
        if cur in visited:
            continue
        visited.add(cur)

        v = graph.get_vertex(cur)
        label = v.get_label()[0] if v and v.get_label() else None
        omic_type = v.get_omic_type() if v else None
        rows.append({
            'node_id': cur,
            'label': label,
            'omic_type': omic_type,
            'depth': depth,
            'parent': parent,
            'via_interaction': via
        })

        if max_depth is not None and depth >= max_depth:
            continue

        def _edge_allowed(edge, is_outbound):
            try:
                inter = edge.get_int_info()["interaction"]["0"]
            except Exception:
                inter = None
            if allowed_edge_types is not None and inter not in allowed_edge_types:
                return False, inter
            if exclude_ppi and inter in {"Activation", "Repression"}:
                other = edge.get_end_vertex() if is_outbound else edge.get_start_vertex()
                if v and v.get_omic_type() == 'protein' and other and other.get_omic_type() == 'protein':
                    return False, inter
            return True, inter

        # outbound
        if direction in ('both', 'outbound'):
            for edge in v.get_outbound_edges():
                allowed, inter = _edge_allowed(edge, True)
                if not allowed:
                    continue
                nxt = edge.get_end_vertex().get_id()
                if nxt not in visited:
                    queue.append((nxt, depth + 1, cur, inter))

        # inbound
        if direction in ('both', 'inbound'):
            for edge in v.get_inbound_edges():
                allowed, inter = _edge_allowed(edge, False)
                if not allowed:
                    continue
                src = edge.get_start_vertex().get_id()
                if src not in visited:
                    queue.append((src, depth + 1, cur, inter))

    df = pd.DataFrame(rows)

    if out_csv_path:
        df.to_csv(out_csv_path, index=False)

    return df, visited

def get_reactions_from_drug_paths(drug_id, graph=None, allowed_edge_types=None, exclude_ppi=True, max_depth=5, max_paths=10):
    """From drug targets run depth-limited BFS per initial node and return reached reaction ids.

    Parameters
    ----------
    drug_id : str
        DrugBank ID
    graph : Graph or None
        If None the default graph is loaded via create_graph().
    allowed_edge_types : set or None
        Interaction types to follow. None means allow all.
    exclude_ppi : bool
        If True skip Activation/Repression between proteins.
    max_depth : int
        Maximum BFS depth (inclusive).
    max_paths : int
        Stop after collecting this many example paths.

    Returns
    -------
    reactions : set
        Set of reaction vertex ids reached from drug targets.
    """
    from collections import deque

    if allowed_edge_types is None:
        allowed_edge_types = {"Repression", "Activation", "translated_to", "transcribed_to", "catalyzes", "catalyzed_by", "part_of"}

    # load targets and graph
    targets = read_drug_targets()
    drug_targets = drug_target(drug_id, targets)

    if graph is None:
        graph = create_graph()

    # build initial nodes from drug_targets
    suffixes = ["_transcript", "_transcript_x", "_protein", "_protein_x"]
    initial_nodes = [g + s for g in drug_targets for s in suffixes if (g + s) in graph.get_vertices()]

    found_paths = []
    reactions = set()

    for start in initial_nodes:
        if len(found_paths) >= max_paths:
            break
        queue = deque([start])
        parent = {start: None}
        depth = {start: 0}

        while queue:
            cur = queue.popleft()
            if depth[cur] >= max_depth:
                continue
            vcur = graph.get_vertex(cur)
            if vcur is None:
                continue

            # outbound
            for e in vcur.get_outbound_edges():
                try:
                    inter = e.get_int_info()["interaction"]["0"]
                except Exception:
                    inter = None
                if allowed_edge_types is not None and inter not in allowed_edge_types:
                    continue
                nxt = e.get_end_vertex().get_id()
                if nxt in parent:
                    continue
                # exclude PPI
                if exclude_ppi and inter in {"Activation", "Repression"}:
                    other = graph.get_vertex(nxt)
                    if vcur.get_omic_type() == 'protein' and other and other.get_omic_type() == 'protein':
                        continue
                parent[nxt] = (cur, inter)
                depth[nxt] = depth[cur] + 1

                v_nxt = graph.get_vertex(nxt)
                if v_nxt and v_nxt.get_omic_type() == 'R':
                    # reconstruct path (kept as example, but not returned) and record reaction
                    path = [nxt]
                    p = nxt
                    while parent[p] is not None:
                        p_prev, p_inter = parent[p]
                        path.append((p_prev, p_inter))
                        p = p_prev
                    path = list(reversed(path))
                    found_paths.append(path)
                    reactions.add(nxt)
                    break

                queue.append(nxt)

            if len(found_paths) >= max_paths:
                break

            # inbound
            for e in vcur.get_inbound_edges():
                try:
                    inter = e.get_int_info()["interaction"]["0"]
                except Exception:
                    inter = None
                if allowed_edge_types is not None and inter not in allowed_edge_types:
                    continue
                src = e.get_start_vertex().get_id()
                if src in parent:
                    continue
                if exclude_ppi and inter in {"Activation", "Repression"}:
                    other = graph.get_vertex(src)
                    if vcur.get_omic_type() == 'protein' and other and other.get_omic_type() == 'protein':
                        continue
                parent[src] = (cur, inter)
                depth[src] = depth[cur] + 1

                v_src = graph.get_vertex(src)
                if v_src and v_src.get_omic_type() == 'R':
                    path = [src]
                    p = src
                    while parent[p] is not None:
                        p_prev, p_inter = parent[p]
                        path.append((p_prev, p_inter))
                        p = p_prev
                    path = list(reversed(path))
                    found_paths.append(path)
                    reactions.add(src)
                    break

                queue.append(src)

    return reactions



