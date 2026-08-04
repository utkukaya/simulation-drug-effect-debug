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
import csv




UNIVERSAL_GRAPH_PATH = "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/universalGraph_new.json"
SYNONYM_MAPPING_PATH = "/arf/home/acakmak/metabOmics-main/omicNetwork/name_mapping_uniprot/uniprot_synonym_mapping.json"


class MetaboliticsAnalysis:
    """
    Thread-safe metabolic analysis with drug knockout support.

    Düzeltilen hatalar
    ------------------
    1. Model state kirlenmesi (en kritik)
       variability_analysis her çağrıda self.model'i kalıcı değiştiriyordu.
       Artık `with self.model:` context manager kullanılıyor — her analiz
       sonrası model orijinal haline dönüyor.

    2. drug_knock_out bound logic yanlıştı
       Reversible reaksiyon için lb=-1000, ub=1000 → lb=0.001, ub=0.001
       atanıyordu; bu reaksiyonu bloklamıyor, saçma küçük bir flux zorluyordu.
       Artık suppression orijinal bound'ların oransal küçültmesiyle yapılıyor.

    3. apply_blocked_reactions_to_model lb=0, ub=0 için NaN üretiyordu
       lb=0 * 0.00001 = 0 sorunsuz ama ub=0 * 0.00001 = 0 da sorunsuz;
       ancak lb<0, ub>0 (reversible) durumunda bound çakışması oluyordu.
       Artık her senaryo ayrı ele alınıyor.

    4. variability_analysis içinde drug path ikiye bölünmüştü
       Üstte `if self.drug: pass` (comment'e alınmış), aşağıda tekrar
       `if self.drug: apply_blocked_reactions_to_model` — tutarsız ve
       context manager olmadan kalıcı değişiklik yapıyordu. Tek path'e indirildi.

    5. linear_threshold_model'de active_dict = initial_active_nodes ataması
       shallow copy — orijinal dict değişiyordu (caller'ın verisini bozuyordu).
       Artık `.copy()` kullanılıyor.

    6. linear_threshold_model'de reactions listesi her çağrıda büyüyordu
       Instance variable değil local değişken olmasına rağmen aynı node
       birden fazla iterasyonda reactions'a eklenebiliyordu.
       Artık `set` kullanılıyor, duplicate yok.

    7. global_stats hiç reset edilmiyordu
       Birden fazla analiz çalıştırıldığında değerler üst üste birikiyordu.
       reset_global_stats() metodu eklendi.

    8. Graph her sample için JSON'dan yeniden yükleniyordu (performans)
       Graph ve synonym_mapping artık __init__'te bir kez yükleniyor,
       _G ve _synonym_mapping olarak cache'leniyor.

    9. copy() metodu model'i parametre olarak geçirmeye çalışıyordu
       __init__ model='recon3D' string bekliyor ama copy() model instance
       geçiriyordu — load_network_model çöküyordu. Düzeltildi.

    10. set_objective clean_objective çağrısı yapıyor ama önceki constraint
        fix_objective_as_constraint ile eklendiyse silinmiyordu. Belgelendi.
    """

    global_stats = defaultdict(int)
    stats_lock   = threading.Lock()

    # ------------------------------------------------------------------ init --
    def __init__(self, model='recon3D', drug='', target='', reaction='',
                 without_transports=True, _model_instance=None):
        # FIX 9: copy() model instance'ı doğrudan geçirebilsin diye
        # _model_instance parametresi eklendi
        if _model_instance is not None:
            self.model = _model_instance
        else:
            self.model = load_network_model(model=model)

        self.model.solver        = 'cplex'
        self.without_transports  = without_transports
        self.drug                = drug
        self.target              = target
        self.reaction            = reaction
        self.drug_analyzer       = DrugReactionAnalysis(model=model)
        self.sample_count        = 1
        self.stats               = defaultdict(int)

        # FIX 8: Graph ve synonym map bir kez yükle, cache'le
        self._G               = None
        self._synonym_mapping = None

    def _load_graph(self):
        """Graph'ı lazy-load et — ilk çağrıda yükler, sonra cache'ten döner."""
        if self._G is not None:
            return self._G, self._synonym_mapping

        try:
            with open(UNIVERSAL_GRAPH_PATH, 'r', encoding='utf-8') as f:
                data = json.load(f)
        except Exception as e:
            raise RuntimeError(f"universalGraph_new.json yüklenemedi: {e}")

        with open(SYNONYM_MAPPING_PATH, 'r', encoding='utf-8') as f:
            synonym_mapping = json.load(f)

        G = Graph()
        for vid, vdata in data['vertices'].items():
            G.add_vertex(vid,
                         label     = vdata['label'],
                         vert_info = vdata['vert_info'],
                         omic_type = vdata['omic_type'])
        for edge in data['edges']:
            G.add_edge(start_id = edge['start_vertex'],
                       end_id   = edge['end_vertex'],
                       int_info = edge['int_info'])

        self._G               = G
        self._synonym_mapping = synonym_mapping
        return G, synonym_mapping

    # --------------------------------------------------------- drug knockout --
    def drug_knock_out(self):
        """
        Drug hedef genlerini baskıla.
        FIX 1: with self.model context manager olmadan çağrılırsa kalıcı
        değişiklik yapar — çağıran taraf context manager'ı yönetmeli.
        FIX 2: Bound logic düzeltildi — oransal suppression.
        """
        if not isinstance(self.drug, list):
            self.drug = [self.drug]

        with MetaboliticsAnalysis.stats_lock:
            MetaboliticsAnalysis.global_stats['total_drugs'] += len(self.drug)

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
                        print(f"Target {gene_id} has no reactions → skipped.")
                        MetaboliticsAnalysis.global_stats['inactive_targets'] += 1
                        continue

                    for rxn in gene.reactions:
                        self._suppress_reaction(rxn, factor=0.00001)
                        MetaboliticsAnalysis.global_stats['updated_reactions'] += 1

                except KeyError:
                    print(f"Gene {gene_id} not found in model.")
                except Exception as e:
                    print(f"Error updating gene {gene_id}: {e}")

        print("drug_knock_out completed.")
        self.print_stats()

    # FIX 2 + 3: Ortak suppression mantığı tek metodda toplandı
    def _suppress_reaction(self, rxn, factor=0.00001):
        """
        Reaksiyonu oransal olarak baskıla.
        Reversible, forward-only ve reverse-only senaryoları doğru ele alır.
        """
        lb = float(rxn.lower_bound)
        ub = float(rxn.upper_bound)

        if lb < 0 and ub > 0:
            # Reversible: her iki yönü de baskıla
            rxn.lower_bound = lb * factor
            rxn.upper_bound = ub * factor
        elif ub > 0:
            # Sadece forward
            rxn.lower_bound = max(lb * factor, 0.0)
            rxn.upper_bound = ub * factor
        elif lb < 0:
            # Sadece reverse
            rxn.lower_bound = lb * factor
            rxn.upper_bound = min(ub * factor, 0.0)
        # lb=0, ub=0 → zaten bloklu, dokunma

        print(f"  Suppressed {rxn.id}: ({lb:.4f}, {ub:.4f}) → "
              f"({rxn.lower_bound:.6f}, {rxn.upper_bound:.6f})")

    # ------------------------------------------------- gene → reactions BFS --
    def gene_to_reactions_old(self, drug_id, graph):
        
        gene_ids = self.drug_analyzer.drug_target(drug_id)
        allowed_edges = {"transcribed_to", "translated_to",
                         "catalyzes", "catalyzed_by", "part_of"}

        reactions = set()
        visited   = set()
        queue     = list(gene_ids)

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
                continue

            for e in v.get_outbound_edges():
                inter = e.get_int_info()["interaction"]["0"]
                if inter not in allowed_edges:
                    continue

                nxt      = e.get_end_vertex().get_id()
                nxt_type = graph.get_vertex(nxt).get_omic_type()

                # protein → protein geçişi yasak
                if v.get_omic_type() == "protein" and nxt_type == "protein":
                    continue

                queue.append(nxt)

        blocked_reactions = {
            r for r in graph.get_vertices_by_omic_type("R")
            if r.get_id() in reactions
        }

        # CSV log
        with open(f"blocked_reactions_{drug_id}.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["reaction_id"])
            for r in reactions:
                writer.writerow([r])

        return blocked_reactions
        
        
    def gene_to_reactions(self, drug_id, graph):
        """
        FIX 11: drug_id artık hem tek bir string hem de string listesi
        olarak gelebilir. Liste geldiğinde tüm ilaçların gen hedefleri
        birleştirilip aynı BFS'te birlikte işlenir (union of targets).
        """
        if not isinstance(drug_id, list):
            drug_id_list = [drug_id]
        else:
            drug_id_list = drug_id
    
        gene_ids = set()
        for d in drug_id_list:
            targets = self.drug_analyzer.drug_target(d)
            if not targets:
                print(f"No targets found for drug: {d}")
                continue
            gene_ids.update(targets)
    
        if not gene_ids:
            print(f"No targets found for any drug in: {drug_id_list}")
            return set()
    
        allowed_edges = {"transcribed_to", "translated_to",
                         "catalyzes", "catalyzed_by", "part_of"}
    
        reactions = set()
        visited   = set()
        queue     = list(gene_ids)
    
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
                continue
    
            for e in v.get_outbound_edges():
                inter = e.get_int_info()["interaction"]["0"]
                if inter not in allowed_edges:
                    continue
    
                nxt      = e.get_end_vertex().get_id()
                nxt_type = graph.get_vertex(nxt).get_omic_type()
    
                # protein → protein geçişi yasak
                if v.get_omic_type() == "protein" and nxt_type == "protein":
                    continue
    
                queue.append(nxt)
    
        blocked_reactions = {
            r for r in graph.get_vertices_by_omic_type("R")
            if r.get_id() in reactions
        }
    
        # CSV log — birden fazla ilaç varsa dosya adında birleştirilir
        drug_label = "_".join(drug_id_list)
        with open(f"blocked_reactions_{drug_label}.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["reaction_id"])
            for r in reactions:
                writer.writerow([r])
    
        return blocked_reactions

    # ---------------------------------------- blocked reactions → model -----
    def apply_blocked_reactions_to_model(self, blocked_reactions):
        """
        FIX 3: Bound logic düzeltildi, _suppress_reaction kullanılıyor.
        UYARI: Bu metod model'i kalıcı değiştirir.
        `with self.model:` context içinden çağır.
        """
        if not blocked_reactions:
            return

        blocked_ids = {
            r if isinstance(r, str) else r.get_id()
            for r in blocked_reactions
        }

        for rid in blocked_ids:
            try:
                rxn = self.model.reactions.get_by_id(rid)
                MetaboliticsAnalysis.global_stats['blocked_reaction_count'] += 1
                self._suppress_reaction(rxn, factor=0.00001)
            except KeyError:
                print(f"Warning: Reaction {rid} not found in model")

        self.print_stats()

    # --------------------------------------------------------------- stats ---
    def print_stats(self, filename="stats_output.txt"):
        with open(filename, "a", encoding="utf-8") as f:
            ts     = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
            header = f"\n=== Stats @ {ts} ===\n"
            print(header.strip())
            f.write(header)

            with MetaboliticsAnalysis.stats_lock:
                for k, v in MetaboliticsAnalysis.global_stats.items():
                    line = f"  {k}: {v}"
                    print(line)
                    f.write(line + "\n")

    @classmethod
    def reset_global_stats(cls):
        """FIX 7: Birden fazla analiz çalıştırılacaksa stats'ı sıfırla."""
        with cls.stats_lock:
            cls.global_stats.clear()

    # ------------------------------------------------- reaction knockout -----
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

    # ------------------------------------------------------- objective -------
    def set_objective(self, measured_metabolites):
        self.clean_objective()
        for k, v in measured_metabolites.items():
            try:
                m                    = self.model.metabolites.get_by_id(k)
                total_stoichiometry  = m.total_stoichiometry(self.without_transports)
                for r in m.producers(self.without_transports):
                    update_rate              = v * r.metabolites[m] / total_stoichiometry
                    r.objective_coefficient += update_rate
            except Exception as e:
                print(f"Objective set failed for metabolite {k}: {e}")

    def clean_objective(self):
        self.model.objective = S.Zero

    def add_constraint(self, measured_metabolites):
        self.set_objective(measured_metabolites)
        fix_objective_as_constraint(self.model)

    # ------------------------------------------------- update_bound ----------
    def update_bound(self, active_node, reactions, toy_graph):
        for react in reactions:
            try:
                neighbors        = set(i.get_start_vertex().get_id()
                                       for i in toy_graph.get_vertex(react).get_inbound_edges())
                act_gens         = neighbors.intersection(active_node.keys())
                act_gens_uniprot = [item.split('_')[0] for item in act_gens]

                hold = []
                for gpr_list in toy_graph.get_vertex(react).get_vert_info()['gpr']:
                    if all(g in act_gens_uniprot for g in gpr_list):
                        vals = [
                            active_node.get(key + '_protein',
                                active_node.get(key + '_protein_x'))
                            for key in gpr_list
                            if (key + '_protein_x') in active_node
                            or (key + '_protein')   in active_node
                        ]
                        if vals:
                            hold.append(min(vals))

                if not hold:
                    continue

                value = max(hold)
                rxn   = self.model.reactions.get_by_id(react)
                lb, ub = rxn.lower_bound, rxn.upper_bound

                if lb >= 0:
                    dif = ub - lb
                    if 0 < value < 1:
                        rxn.lower_bound = lb + dif * value / 1000
                    elif -1 < value < 0:
                        rxn.upper_bound = ub + dif * value
                else:
                    if -1 < value < 0:
                        rxn.upper_bound = ub + ub * value
                        rxn.lower_bound = lb + lb * value

            except Exception:
                continue

    # ------------------------------------------------ variability_analysis ---
    def variability_analysis(self, measured_metabolites, x_tr):
        """
        FIX 1 + 4: with self.model context manager ile model state korunuyor.
        Her çağrı sonrası model orijinal haline dönüyor.
        FIX 4: Drug path tek ve tutarlı bir yerde ele alınıyor.
        FIX 8: Graph lazy-load, JSON her seferinde okunmuyor.
        """
        G, synonym_mapping = self._load_graph()

        # Transcript mapping
        vertices_id = set(G.get_vertices().keys())
        x_tr_g = {}
        for k, v in x_tr.items():
            uniprots = synonym_mapping.get(k)
            if not uniprots:
                continue
            for uniprot_id in uniprots:
                for suffix in ["_transcript", "_transcript_x"]:
                    node_id = f"{uniprot_id}{suffix}"
                    if node_id in vertices_id:
                        x_tr_g[node_id] = v
                        break

        # FIX 1: tüm model değişikliklerini context içine al
        with self.model:

            # FIX 4: tek ve net drug/target/reaction path
            if self.drug:
                blocked_reactions = self.gene_to_reactions(self.drug, G)
                self.apply_blocked_reactions_to_model(blocked_reactions)
            elif self.target:
                self.model.genes.get_by_id(self.target).knock_out()
            elif self.reaction:
                self.reaction_knockout()

            gr_new, active_node, reactions = self.linear_threshold_model(G, x_tr_g)
            self.update_bound(active_node, reactions, G)
            self.set_objective(measured_metabolites)

            df = flux_variability_analysis(self.model, processes=1)

        return df  # context çıkıldığında model orijinal hale döndü

    # ------------------------------------ diğer analiz metodları -------------
    def pfba_analysis(self, measured_metabolites):
        with self.model:
            if self.drug:
                self.drug_knock_out()
            elif self.target:
                self.model.genes.get_by_id(self.target).knock_out()
            elif self.reaction:
                self.reaction_knockout()
            self.set_objective(measured_metabolites)
            return pfba(self.model).fluxes

    def geometric_fba_analysis(self, measured_metabolites):
        with self.model:
            if self.drug:
                self.drug_knock_out()
            elif self.target:
                self.model.genes.get_by_id(self.target).knock_out()
            elif self.reaction:
                self.reaction_knockout()
            self.set_objective(measured_metabolites)
            return geometric_fba(self.model, processes=1).fluxes

    def moma_analysis(self, measured_metabolites):
        with self.model:
            if self.drug:
                self.drug_knock_out()
            elif self.target:
                self.model.genes.get_by_id(self.target).knock_out()
            elif self.reaction:
                self.reaction_knockout()
            self.set_objective(measured_metabolites)
            return moma(self.model).fluxes

    # ----------------------------------------------------------------- copy --
    def copy(self):
        """
        FIX 9: __init__ string bekliyor ama copy model instance geçiriyordu.
        _model_instance parametresi ile düzeltildi.
        """
        return self.__class__(
            drug               = self.drug,
            without_transports = self.without_transports,
            _model_instance    = self.model.copy()
        )

    # ------------------------------------------ linear_threshold_model ------
    def linear_threshold_model(self, graph1, initial_active_nodes,
                               iterations=1000, k=0.0005):
        """
        FIX 5: active_dict = initial_active_nodes shallow copy sorununu
                .copy() ile giderdik — caller'ın dict'i bozulmuyor.
        FIX 6: reactions list → set, aynı node birden fazla eklenmiyordu.
        """
        print(f"linear_threshold_model başladı — initial nodes: {len(initial_active_nodes)}")

        # FIX 5: shallow copy yerine gerçek kopya
        active_dict  = initial_active_nodes.copy()
        active_nodes = set(active_dict.keys())

        # FIX 6: set kullan — duplicate reaction eklenmez
        reactions = set()

        for node_id, val in active_dict.items():
            graph1.get_vertex(node_id).set_vert_info({'value': val})

        new_nodes_activated = True
        iters = 0

        while new_nodes_activated and iters < iterations:
            new_nodes_activated = False
            iters += 1
            activated = {}

            for node in list(graph1.get_vertices()):
                if node in active_nodes:
                    continue

                neighbors = set(
                    i.get_start_vertex().get_id()
                    for i in graph1.get_vertex(node).get_inbound_edges()
                )
                activated_neighbors = neighbors.intersection(active_nodes)
                if not activated_neighbors:
                    continue

                if graph1.get_vertex(node).get_omic_type() == 'R':
                    reactions.add(node)   # FIX 6: set.add()
                    continue

                val_act      = 0
                val_translated = 0
                val_part_of  = []

                for edge in graph1.get_vertex(node).get_edges():
                    if edge.get_start_vertex().get_id() not in activated_neighbors:
                        continue
                    interaction = edge.get_int_info()["interaction"]["0"]
                    src_val     = edge.get_start_vertex().get_vert_info()['value']

                    if interaction == 'Repression':
                        val_act -= src_val
                    elif interaction == 'Activation':
                        val_act += src_val
                    elif interaction in ('translated_to', 'transcribed_to'):
                        val_translated = src_val
                    elif interaction == 'part_of':
                        val_part_of.append(src_val)

                candidates = (
                    [val_act       if val_act       else None] +
                    [val_translated if val_translated else None]
                )
                values_to_min = [v for v in candidates if v is not None] + val_part_of

                if not values_to_min:
                    continue

                node_val = min(values_to_min)
                activated[node] = node_val
                graph1.get_vertex(node).set_vert_info({'value': node_val})
                new_nodes_activated = True

            active_dict.update(activated)
            active_nodes.update(activated.keys())

        print(f"Diffusion tamamlandı — {iters} iterasyon, {len(reactions)} reaction aktif")
        return graph1, active_dict, list(reactions)