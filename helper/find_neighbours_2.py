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
        


def get_reactions_from_drug_paths(drug_id, graph=None, allowed_edge_types=None, exclude_ppi=True, max_depth=5, out_csv=None, max_nodes=200000):
    """Return all reaction ids reachable from a drug's target-derived start nodes.

    Traversal is forward-only: from the starting nodes follow only outbound edges
    (no inbound edge exploration). This prevents wide expansion caused by following
    incoming edges of visited nodes.
    """
    from collections import deque

    if allowed_edge_types is None:
        allowed_edge_types = {"Repression", "Activation", "translated_to", "transcribed_to", "part_of", "catalyzes", "catalyzed_by", "has_part"}

    targets = read_drug_targets()
    drug_targets = drug_target(drug_id, targets)

    if graph is None:
        graph = create_graph()

    suffixes = ["_transcript", "_transcript_x", "_protein", "_protein_x"]
    initial_nodes = [g + s for g in drug_targets for s in suffixes if (g + s) in graph.get_vertices()]

    reactions = set()
    visited = set()
    nodes_seen = 0

    for start in initial_nodes:
        if start in visited:
            continue

        queue = deque([(start, 0)])
        visited.add(start)
        nodes_seen += 1

        while queue:
            cur, depth = queue.popleft()

            # if nodes_seen > max_nodes:
            #     print(f"Stopping search: exceeded max_nodes={max_nodes}")
            #     queue.clear()
            #     break

            # if depth > max_depth:
            #     continue

            vcur = graph.get_vertex(cur)
            if vcur is None:
                continue

            # If current node is a reaction, record it but do not expand from it
            if vcur.get_omic_type() == 'R':
                reactions.add(cur)
                continue

            # Forward-only: explore outbound edges only
            for e in vcur.get_outbound_edges():
                try:
                    inter = e.get_int_info()["interaction"]["0"]
                except Exception:
                    inter = None
                if allowed_edge_types is not None and inter not in allowed_edge_types:
                    continue
                nxt = e.get_end_vertex().get_id()
                if nxt in visited:
                    continue
                # exclude PPI when both endpoints are proteins
                if exclude_ppi and inter in {"Activation", "Repression"}:
                    other = graph.get_vertex(nxt)
                    if vcur.get_omic_type() == 'protein' and other and other.get_omic_type() == 'protein':
                        continue
                visited.add(nxt)
                nodes_seen += 1
                queue.append((nxt, depth + 1))

    # optionally save reactions to CSV
    if out_csv:
        rows = []
        for r in sorted(reactions):
            v = graph.get_vertex(r)
            if v is None:
                rows.append({"reaction_id": r, "label": None, "gpr": None})
                continue
            label = v.get_label()[0] if v.get_label() else None
            vert_info = v.get_vert_info() or {}
            gpr = vert_info.get("gpr") if vert_info else None
            rows.append({"reaction_id": r, "label": label, "gpr": gpr})
        try:
            import pandas as _pd
            _pd.DataFrame(rows).to_csv(out_csv, index=False)
        except Exception as e:
            print(f"Failed to write out_csv {out_csv}: {e}")

    return reactions


def build_drug_initial_nodes(drug_targets, graph, strength=-1.0):
        initial_active_nodes = {}

        # Prefer transcript nodes but also include protein variants and plain gene id
        suffixes = ["_transcript", "_transcript_x", "_protein", "_protein_x", ""]
        for gene in drug_targets:
            for suffix in suffixes:
                node_id = gene + suffix
                if node_id in graph.get_vertices():
                    # avoid overwriting if multiple variants found
                    if node_id not in initial_active_nodes:
                        initial_active_nodes[node_id] = strength

        return initial_active_nodes

def linear_threshold_model(drug_id, graph1, iterations=1000, k=0.0005):
        targets = read_drug_targets()

        drug_targets = drug_target(drug_id, targets)


        initial_active_nodes = build_drug_initial_nodes(drug_targets, graph1, strength=1.0)        

        print("initial active nodes: ", initial_active_nodes)

        active_dict = initial_active_nodes
        active_nodes = set(initial_active_nodes.keys())
        reactions = set()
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
                            print(node)
                            print(len(activated_neighbors))
                            print("activated neighbors: ", activated_neighbors)
                            reactions.add(node)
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
                            # print(f"values_to_min is empty {values_to_min} for node {node}")
                            continue
                        activated[node] = min(values_to_min)
                        graph1.get_vertex(node).set_vert_info({'value': activated[node]})
                        new_nodes_activated = True
            active_dict.update(activated)
            active_nodes.update(activated.keys())
        print("number of iteration in diffusion process : ", iters)
        return graph1, active_dict, reactions

def linear_threshold_with_gpr(
    drug_id,
    graph=None,
    allowed_edge_types=None,
    exclude_ppi=True,
    iterations=500,
    node_threshold=-0.1,
    reaction_threshold=-0.1,
    reaction_threshold_percentile=None,
    min_active_inputs=1,
    min_signal_magnitude=0.2,
    initial_strength=-1.0,
    out_reactions_csv=None,
    debug=False
):
    """Linear-threshold propagation from drug targets with GPR and stricter filtering.

    If debug=True, prints diagnostic information to help find why no nodes/reactions are found.
    """
    # default to metabolic/translation/catalysis edges (avoid Activation/Repression by default)
    if allowed_edge_types is None:
        allowed_edge_types = {"translated_to", "transcribed_to", "part_of", "catalyzes", "catalyzed_by", "has_part"}

    if graph is None:
        graph = create_graph()

    # build initial active nodes (prefer transcript starts)
    targets = read_drug_targets()
    drug_targets = drug_target(drug_id, targets)
    initial_active_nodes = build_drug_initial_nodes(drug_targets, graph, strength=initial_strength)

    if debug:
        print("[DEBUG] drug_id:", drug_id)
        print("[DEBUG] drug_targets (count):", len(drug_targets))
        print(drug_targets[:30])
        print("[DEBUG] initial_active_nodes (count):", len(initial_active_nodes))
        if len(initial_active_nodes) == 0:
            # try fuzzy matching: list any vertices that start with target token
            verts = list(graph.get_vertices().keys())
            samples = {}
            for g in (drug_targets or [])[:50]:
                matches = [v for v in verts if v.startswith(g)]
                if matches:
                    samples[g] = matches[:10]
            print("[DEBUG] No exact initial nodes found. Sample prefix matches (up to 10 each):")
            for k, v in samples.items():
                print(f"  {k} -> {v}")

    # initialize
    active_dict = dict(initial_active_nodes)
    active_nodes = set(initial_active_nodes.keys())

    # set initial vertex values (preserve existing vert_info)
    for nid, val in active_dict.items():
        v = graph.get_vertex(nid)
        if v is not None:
            vi = v.get_vert_info() or {}
            vi["value"] = val
            v.set_vert_info(vi)

    blocked_reactions = set()
    reactions_values = {}

    # helper to get numeric value for a protein id used in GPR
    def _protein_value_lookup(protein_token):
        # try common vertex id variants
        candidates = [protein_token + suffix for suffix in ["_protein", "_protein_x"]] + [protein_token]
        for c in candidates:
            v = graph.get_vertex(c)
            if v is not None:
                vi = v.get_vert_info() or {}
                return vi.get("value", 0.0)
        return 0.0

    # propagate
    for it in range(iterations):
        newly_activated = {}

        # iterate over all vertices and compute incoming signal from currently active nodes
        for node_id in list(graph.get_vertices()):
            if node_id in active_nodes:
                continue

            v = graph.get_vertex(node_id)
            if v is None:
                continue

            # compute contributions from inbound edges
            total_signal = 0.0
            has_active_input = False
            activated_neighbors = []

            for e in v.get_inbound_edges():
                try:
                    inter = e.get_int_info()["interaction"]["0"]
                except Exception:
                    inter = None

                if allowed_edge_types is not None and inter not in allowed_edge_types:
                    continue

                src = e.get_start_vertex()
                if src is None:
                    continue
                src_id = src.get_id()
                if src_id not in active_nodes:
                    continue

                # optionally exclude PPI edges
                if exclude_ppi and inter in {"Activation", "Repression"}:
                    if src.get_omic_type() == 'protein' and v.get_omic_type() == 'protein':
                        continue

                try:
                    weight = e.get_int_info().get("weight", 1.0)
                except Exception:
                    weight = 1.0

                sign = -1 if inter == "Repression" else 1
                src_val = src.get_vert_info().get("value", 0.0)
                total_signal += sign * weight * src_val
                activated_neighbors.append(src_id)
                has_active_input = True

            if not has_active_input:
                continue

            # If node is a reaction, evaluate GPR using current protein values
            if v.get_omic_type() == 'R':
                vert_info = v.get_vert_info() or {}
                gpr = vert_info.get("gpr") or []

                # gpr expected as list of lists (OR of AND groups)
                or_values = []
                for and_group in gpr:
                    if not and_group:
                        continue
                    # get numeric values for each protein token in group
                    vals = [_protein_value_lookup(p) for p in and_group]
                    if not vals:
                        continue
                    or_values.append(min(vals))

                if not or_values:
                    # no protein info — treat reaction_value as 0 (neutral)
                    reaction_value = 0.0
                else:
                    reaction_value = max(or_values)

                reactions_values[node_id] = reaction_value
                # decide blocked later after collecting all reaction values
                continue

            # Activation criteria: require number of active inputs and magnitude
            if len(activated_neighbors) < max(1, min_active_inputs):
                continue
            if abs(total_signal) < abs(min_signal_magnitude):
                continue
            # For inhibitory modeling, we expect more negative values to activate block
            if total_signal <= node_threshold:
                newly_activated[node_id] = total_signal

        if not newly_activated:
            if debug:
                print(f"[DEBUG] No newly activated nodes at iteration {it}")
            break

        for nid, val in newly_activated.items():
            active_dict[nid] = val
            active_nodes.add(nid)
            v = graph.get_vertex(nid)
            if v is not None:
                vi = v.get_vert_info() or {}
                vi["value"] = val
                v.set_vert_info(vi)

    # after propagation, compute reaction threshold if percentile requested
    if reaction_threshold_percentile is not None and reactions_values:
        try:
            import numpy as _np
            vals = _np.array(list(reactions_values.values()))
            reaction_threshold = float(_np.percentile(vals, reaction_threshold_percentile))
        except Exception:
            pass

    # build reactions dataframe and blocked set
    rows = []
    for rid, val in reactions_values.items():
        v = graph.get_vertex(rid)
        label = v.get_label()[0] if v and v.get_label() else None
        vert_info = v.get_vert_info() or {}
        gpr = vert_info.get("gpr") if vert_info else None
        blocked = (val <= reaction_threshold)
        if blocked:
            blocked_reactions.add(rid)
        rows.append({"reaction_id": rid, "label": label, "gpr": gpr, "value": val, "blocked": blocked})

    try:
        import pandas as _pd
        df_reactions = _pd.DataFrame(rows)
        if out_reactions_csv:
            df_reactions.to_csv(out_reactions_csv, index=False)
    except Exception:
        df_reactions = None

    if debug:
        print("[DEBUG] propagation finished")
        print("[DEBUG] active node count:", len(active_dict))
        print("[DEBUG] reactions evaluated:", len(reactions_values))
        if reactions_values:
            try:
                import numpy as _np
                vals = _np.array(list(reactions_values.values()))
                print("[DEBUG] reaction values: min/mean/median/max ->", vals.min(), vals.mean(), _np.median(vals), vals.max())
            except Exception:
                pass

    return graph, active_dict, df_reactions, blocked_reactions


