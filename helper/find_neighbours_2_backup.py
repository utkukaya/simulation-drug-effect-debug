import os 
import json
import json
from omicNetwork.graph import Graph
import pandas as pd

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

def create_graph():
        try:
            with open(
                f"{BASE_DIR}/../omicNetwork/Databases/universalGraph_with_omniPath_enh_prom_Filtered.json",
                # f"{BASE_DIR}/../omicNetwork/Databases/universalGraph_new.json",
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



