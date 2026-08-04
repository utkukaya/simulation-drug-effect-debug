from cobra.flux_analysis.variability import flux_variability_analysis
from cobra.flux_analysis.geometric import geometric_fba
from cobra.flux_analysis.parsimonious import pfba
from cobra.flux_analysis.moma import moma
from cobra.util import fix_objective_as_constraint
from sympy.core.singleton import S
from .drugAnalysis import DrugReactionAnalysis
from omicNetwork.graph import Graph
from datetime import datetime
from collections import defaultdict
import threading
import json
import numpy as np
import pandas as pd
from utils import load_network_model
from datetime import datetime
import math
from cobra import Reaction
import extensions



class MetaboliticsAnalysis:
    """Thread-safe metabolic analysis with drug knockout support."""
    global_stats = defaultdict(int)
    stats_lock = threading.Lock() 

    def __init__(self, model='recon3D', drug='', target='', reaction='', without_transports=True):
        self.model = load_network_model(model=model)
        self.model.solver = 'cplex'
        self.without_transports = without_transports
        self.drug = drug
        self.target = target
        self.reaction = reaction
        self.drug_analyzer = DrugReactionAnalysis(model=model)
        self.sample_count = 1
        self.stats = defaultdict(int)

    def drug_knock_out(self):
        """Inactivate each target for each drug with stats and thread safety."""
        try:
            print("drug_knock_out started...")

            if not isinstance(self.drug, list):
                self.drug = [self.drug]

            with MetaboliticsAnalysis.stats_lock:
                MetaboliticsAnalysis.global_stats['total_drugs'] += len(self.drug)
            # self.stats['total_drugs'] = len(self.drug)

            for drug in self.drug:
                targets = self.drug_analyzer.drug_target(drug)
                if not targets:
                    MetaboliticsAnalysis.global_stats['notfound_targets'] += 1
                    print(f"No targets found for drug: {drug}")
                    continue

                MetaboliticsAnalysis.global_stats['total_targets'] += len(targets)
                for gene_id in targets:
                    try:
                        gene = self.model.genes.get_by_id(gene_id)
                        MetaboliticsAnalysis.global_stats['matched_targets'] += 1
                        if not gene.reactions:
                            print(f"Target {gene_id} has no reactions → set as inactivated.")
                            MetaboliticsAnalysis.global_stats['inactive_targets'] += 1
                            continue

                        for rxn in gene.reactions:
                            old_ub = float(rxn.upper_bound)
                            old_lb = float(rxn.lower_bound)
                            rxn.upper_bound = 0.001 if old_ub > 0 else (0 if old_ub == 0 else -0.001)
                            rxn.lower_bound = 0 if old_lb == 0 else (-0.001 if old_lb < 0 else 0.001)
                            MetaboliticsAnalysis.global_stats['updated_reactions'] += 1
                        # for rxn in gene.reactions:
                        #     old_ub = float(rxn.upper_bound)
                        #     old_lb = float(rxn.lower_bound)

                        #     # %90 suppression → %10 kapasite bırak
                        #     new_ub = old_ub * 0.00000001
                        #     new_lb = old_lb * 0.00000001

                        #     rxn.upper_bound = new_ub
                        #     rxn.lower_bound = new_lb

                        #     MetaboliticsAnalysis.global_stats['updated_reactions'] += 1

                        #     print(
                        #         f"Suppressed reaction {rxn.id} by 90%: "
                        #         f"bounds ({old_lb}, {old_ub}) → ({new_lb}, {new_ub})"
                        #     )


                    except Exception as e:
                        print(f"Error updating gene {gene_id}: {e}")
                        continue

            print("drug_knock_out completed.")
            self.print_stats()

        except Exception as e:
            print(f"drug_knock_out failed with error: {e}")

    def gene_to_reactions(self, drug_id, graph):
        gene_ids = self.drug_analyzer.drug_target(drug_id)
        allowed_edges = {
            "transcribed_to",
            "translated_to",
            "catalyzes",
            "catalyzed_by",
            "part_of"
        }

        reactions = set()
        visited = set()
        queue = list(gene_ids)

        while queue:
            node = queue.pop(0)
            if node in visited:
                continue
            visited.add(node)

            v = graph.get_vertex(node)
            if v is None:
                continue

            if v.get_omic_type() == "R":
                reactions.add(node)
                continue   # 🔴 reaction’da dur

            for e in v.get_outbound_edges():
                inter = e.get_int_info()["interaction"]["0"]
                if inter not in allowed_edges:
                    continue

                nxt = e.get_end_vertex().get_id()
                nxt_type = graph.get_vertex(nxt).get_omic_type()

                # ❌ protein → protein yasak
                if v.get_omic_type() == "protein" and nxt_type == "protein":
                    continue

                queue.append(nxt)

        blocked_reactions = set()
        for reaction in graph.get_vertices_by_omic_type("R"):
            if reaction.get_id() not in reactions:
                continue
            blocked_reactions.add(reaction)

        import csv

        with open(f"blocked_reactions_{drug_id}.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["reaction_id"])  # header
            for r in set(reactions):
                writer.writerow([r])
                
        return blocked_reactions
        # return reactions
        





    def apply_blocked_reactions_to_model(self, blocked_reactions):
        """
        blocked_reactions kümesindeki reaksiyonların Recon3D modelinde
        lower/upper bound değerlerini günceller.
        
        Parametreler:
        model: cobra.Model (Recon3D modeli)
        blocked_reactions: set (network_graph'tan dönen vertex nesneleri)
        lb: float, yeni lower bound
        ub: float, yeni upper bound
        """
        if not blocked_reactions:
            return  # HİÇBİR ŞEY YAPMA
        # blocked_ids = {r.get_id().split("_")[0] for r in blocked_reactions}
        blocked_ids = {
            r if isinstance(r, str) else r.get_id()
            for r in blocked_reactions
        }
        # for rid in blocked_ids:
        #     if rid in self.model.reactions:
        #         rxn = self.model.reactions.get_by_id(rid)
        #         MetaboliticsAnalysis.global_stats['blocked_reaction_count'] += 1
        #         if rxn.lower_bound < 0:
        #             rxn.lower_bound = -0.001
        #             rxn.upper_bound = 0.001
        #             print(f"Blocked {rid}: bounds set to ({-0.001}, {0.001})")
        #         else:
        #             rxn.lower_bound = -0.001
        #             rxn.upper_bound = 0.0001
        #             print(f"Blocked {rid}: bounds set to ({0}, {0})")
        #     else:
        #         print(f"Warning: Reaction {rid} not found in model")
        for rid in blocked_ids:
            if rid in self.model.reactions:
                rxn = self.model.reactions.get_by_id(rid)
                MetaboliticsAnalysis.global_stats['blocked_reaction_count'] += 1

                # Orijinal sınırları al
                lb = rxn.lower_bound
                ub = rxn.upper_bound

                # %90 suppression → %10 kapasite bırak
                rxn.lower_bound = lb * 0.1
                rxn.upper_bound = ub * 0.1

                print(
                    f"Suppressed {rid} by 90%: "
                    f"bounds ({lb}, {ub}) → ({rxn.lower_bound}, {rxn.upper_bound})"
                )
            else:
                print(f"Warning: Reaction {rid} not found in model")

        self.print_stats()



    def print_stats(self, filename="stats_output.txt"):
        """Print both local and global statistics safely and save to a file."""
        with open(filename, "a", encoding="utf-8") as f:
            timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
            header = f"\n=== Stats Recorded at {timestamp} ===\n"
            
            print(header.strip())
            f.write(header)

            # Global Stats
            with MetaboliticsAnalysis.stats_lock:
                print("\n=== Global Stats ===")
                f.write("\n=== Global Stats ===\n")
                for k, v in MetaboliticsAnalysis.global_stats.items():
                    line = f"{k}: {v}"
                    print(line)
                    f.write(line + "\n")
                print("================================")
                f.write("================================\n")


    def reaction_knockout(self):
        if not isinstance(self.reaction, list):
            self.reaction = [self.reaction]
        for r_id in self.reaction:
            try:
                r = self.model.reactions.get_by_id(r_id)
                r.lower_bound = 0
                r.upper_bound = 0
            except Exception as e:
                print(f"Reaction knockout failed for {r_id}: {e}")

    def set_objective(self, measured_metabolites):
        self.clean_objective()
        for k, v in measured_metabolites.items():
            try:
                m = self.model.metabolites.get_by_id(k)
                total_stoichiometry = m.total_stoichiometry(self.without_transports)
                for r in m.producers(self.without_transports):
                    update_rate = v * r.metabolites[m] / total_stoichiometry
                    r.objective_coefficient += update_rate
            except Exception as e:
                print(f"Objective set failed for metabolite {k}: {e}")

    def add_constraint(self, measured_metabolites):
        '''
        Add measurements as constraint to model.

        :param dict measured_metabolites: dict in which keys are metabolite names 
            and values are float numbers represent fold changes in metabolites.
        '''
        self.set_objective(measured_metabolites)
        fix_objective_as_constraint(self.model)


    def update_bound(self, active_node, reactions, toy_graph):

        '''Updates update reaction bound for given predicted gens.

        :param dict active_node : dict in which keys are activated genes(transcriptom) names
            and values are float numbers represent fold changes in genes(transcriptom).
        :param list reactions : activated reactions
        :param toy_graph : transcriptomic graph'''

        infeasable_react = 0
        count = 0
        for react in reactions:
            try:
                # Aktif edilmiş reaksiyonun komşularını al (reaksiyonu aktive eden genler olmuş oluyor)
                neighbors = set(
                    i.get_start_vertex().get_id() for i in toy_graph.get_vertex(react).get_inbound_edges())
                # difussion'da aktive edilmişler ile kesişimini al
                act_gens = neighbors.intersection(list(active_node.keys()))
                # kesişen genleri uniprot idleri ile tut
                act_gens_uniprot = [item.split('_')[0] for item in act_gens]

                # gpr'daki genleri uniprot id'leri ile sakla. kuralına uyanları ayır
                hold = []
                for gpr_list in toy_graph.get_vertex(react).get_vert_info()['gpr']:
                    valid_gene = True
                    for gene in gpr_list:
                        if gene not in act_gens_uniprot:
                            valid_gene = False
                            break
                    if valid_gene:
                        hold.append(min(active_node.get(key + '_protein', active_node.get(key + '_protein_x'))
                                        for key in gpr_list
                                        if key + '_protein_x' in active_node or key + '_protein' in active_node))

                if len(hold) == 0 :
                    continue
                value = max(hold)
                if value == 0:
                    count += 1
                #dosya.write("Reaction : {}\n".format(react))
                #dosya.write(
                #    "before update lower bound : {}\n".format(self.model.reactions.get_by_id(react).lower_bound))
                #dosya.write(
                #    "before update upper bound : {}\n".format(self.model.reactions.get_by_id(react).upper_bound))
                #dosya.write("value : {}\n".format(value))
                if self.model.reactions.get_by_id(react).lower_bound >= 0:
                    dif = self.model.reactions.get_by_id(react).upper_bound - self.model.reactions.get_by_id(
                        react).lower_bound
                    if value > 0 and value < 1:
                        #self.model.reactions.get_by_id(react).lower_bound = round(
                        #    (self.model.reactions.get_by_id(react).lower_bound + dif * value / 1000), 3)
                        self.model.reactions.get_by_id(react).lower_bound = self.model.reactions.get_by_id(react).lower_bound + dif * value / 1000
                    elif value < 0 and value > -1:
                        #self.model.reactions.get_by_id(react).upper_bound = round(
                        #    (self.model.reactions.get_by_id(react).upper_bound + dif * value), 3)
                        self.model.reactions.get_by_id(react).upper_bound = self.model.reactions.get_by_id(react).upper_bound + dif * value
                    else:
                        infeasable_react += 1
                else:
                    if value < 0 and value > -1:
                        #self.model.reactions.get_by_id(react).upper_bound = round((self.model.reactions.get_by_id(
                        #    react).upper_bound + self.model.reactions.get_by_id(react).upper_bound * value), 3)
                        #self.model.reactions.get_by_id(react).lower_bound = round((self.model.reactions.get_by_id(
                        #    react).lower_bound + self.model.reactions.get_by_id(react).lower_bound * value), 3)
                        self.model.reactions.get_by_id(react).upper_bound = self.model.reactions.get_by_id(react).upper_bound + self.model.reactions.get_by_id(react).upper_bound * value
                        self.model.reactions.get_by_id(react).lower_bound = self.model.reactions.get_by_id(react).lower_bound + self.model.reactions.get_by_id(react).lower_bound * value
            except Exception as e:
                #dosya.write("Error occured: {}\n".format(str(e)))
                continue
            #dosya.write(
            #    "after update lower bound : {}\n".format(self.model.reactions.get_by_id(react).lower_bound))
            #dosya.write(
            #    "after update upper bound : {}\n".format(self.model.reactions.get_by_id(react).upper_bound))


    def variability_analysis(self, measured_metabolites, x_tr):
        if self.drug != '':
            print(self.drug)
            # self.drug_knock_out()
        elif self.target != '':
            self.model.genes.get_by_id(self.target).knock_out()
        elif self.reaction != '':
            self.reaction_knockout()

        try:
            with open('/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/universalGraph_new.json', 'r', encoding='utf-8') as file:
                data = json.load(file)
        except Exception as e:
            print(f"Failed to load universalGraph_new.json: {e}")
            return None
        G = Graph()
        # with open('/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/labelGraph_new.json', 'r') as json_file:
        #     label_graph = json.load(json_file)
        #with open('../omicNetwork/Databases/labelGraph_new.json', 'r') as json_file:
        #    label_graph = json.load(json_file)
        with open("/arf/home/acakmak/metabOmics-main/omicNetwork/name_mapping_uniprot/uniprot_synonym_mapping.json", "r", encoding="utf-8") as f:
            synonym_mapping_dict = json.load(f)

        for vertex in data['vertices']:
            G.add_vertex(vertex, label=data['vertices'][vertex]['label'],
                         vert_info=data['vertices'][vertex]['vert_info'],
                         omic_type=data['vertices'][vertex]['omic_type'])
        for edge in data['edges']:
            G.add_edge(start_id=edge['start_vertex'], end_id=edge['end_vertex'], int_info=edge['int_info'])

        vertices_id = set(G.get_vertices().keys())

        x_tr_g = {}
        for k, v in x_tr.items():
            uniprots = synonym_mapping_dict.get(k)
            if not uniprots:
                # print(f"No mapping found for {k}")
                continue

            for uniprot_id in uniprots:
                transcript_id = f"{uniprot_id}_transcript"
                transcript_x_id = f"{uniprot_id}_transcript_x"

                if transcript_id in vertices_id:
                    x_tr_g[transcript_id] = v
                    break
                elif transcript_x_id in vertices_id:
                    x_tr_g[transcript_x_id] = v
                    break

        if self.drug:
            print("geldi 1")
            blocked_reactions = self.gene_to_reactions(self.drug, G)
            print("geldi 2")
            self.apply_blocked_reactions_to_model(blocked_reactions)

        # print("geldi 3")
        gr_new, active_node, reactions = self.linear_threshold_model(G, x_tr_g)
        print("geldi 4")


        self.update_bound(active_node, reactions, G)
        print("geldi 5")
        self.set_objective(measured_metabolites)
        print("geldi 6")
        count = 0
        df = flux_variability_analysis(self.model, processes=1)
        print("geldi 7")
        return df
    
    def build_drug_initial_nodes(self, drug_targets, graph, strength=-1.0):
        initial_active_nodes = {}

        for gene in drug_targets:
            for suffix in ["_transcript", "_transcript_x", "_protein", "_protein_x"]:
                node_id = gene + suffix
                if node_id in graph.get_vertices():
                    initial_active_nodes[node_id] = strength  # INHIBITION

        return initial_active_nodes


    def get_blocked_reactions_from_diffusion(self, active_node, reactions, threshold=-0.1):
        blocked = set()

        for r in reactions:
            val = active_node.get(r, 0)
            if val <= threshold:
                blocked.add(r)

        return blocked


    def pfba_analysis(self, measured_metabolites):
        if self.drug:
            self.drug_knock_out()
        elif self.target:
            self.model.genes.get_by_id(self.target).knock_out()
        elif self.reaction:
            self.reaction_knockout()

        self.set_objective(measured_metabolites)
        solution = pfba(self.model)
        return solution.fluxes
    
    def geometric_fba_analysis(self, measured_metabolites):
        if self.drug != '':
            self.drug_knock_out()
        elif self.target != '':
            self.model.genes.get_by_id(self.target).knock_out()
        elif self.reaction != '':
            self.reaction_knockout()

        self.set_objective(measured_metabolites)

        solution = geometric_fba(self.model, processes=1)

        return solution.fluxes
    
    def moma_analysis(self, measured_metabolites):
        if self.drug != '':
            self.drug_knock_out()
        elif self.target != '':
            self.model.genes.get_by_id(self.target).knock_out()
        elif self.reaction != '':
            self.reaction_knockout()

        self.set_objective(measured_metabolites)

        solution = moma(self.model)

        return solution.fluxes


    def clean_objective(self):
        '''
        Cleans previous objective.
        '''
        self.model.objective = S.Zero

    def copy(self):
        print("in copy func. :", self.drug if isinstance(self.drug, list) else [self.drug] if self.drug else [], " - ", self.drug)
        """Safe copy for parallel processing."""
        return self.__class__(
            model=self.model.copy(),
            drug =self.drug,
            # drug=(self.drug if isinstance(self.drug, list) else [self.drug] if self.drug else []),
            without_transports=self.without_transports
        )
    

    def linear_threshold_model(self, graph1, initial_active_nodes, iterations=1000, k=0.0005):
        print("geldi 4")
        print("initial active nodes : ", len(initial_active_nodes))
        active_dict = initial_active_nodes
        active_nodes = set(initial_active_nodes.keys())
        reactions = []
        for i in active_dict:
            graph1.get_vertex(i).set_vert_info({'value': active_dict[i]})
        new_nodes_activated = True
        iters = 0
        print("geldi 5")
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
        print("geldi 6")
        return graph1, active_dict, reactions

    def random_walk_diffusion(
        self,
        graph,
        initial_nodes,        # dict: {node_id: initial_value}  (ör: -1.0)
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

            # convergence check
            if np.linalg.norm(v_new - v, ord=1) < tol:
                break

            v = v_new

        return {node: float(v[idx[node]]) for node in nodes}

    def get_blocked_reactions(
        self,
        scores,
        graph,
        threshold=-0.0001   # örn: -0.001
    ):
        blocked = [
            {
                "reaction_id": v,
                "value": scores[v]
            }
            for v in scores
            if graph.get_vertex(v).get_omic_type() == "R"
            and scores[v] <= threshold
        ]

        blocked_df = pd.DataFrame(blocked)

        return blocked_df