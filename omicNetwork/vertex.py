class Vertex :
    def __init__(self, id, label=[], directed=True, vert_info = {}, omic_type = "") :
        self.__id = id
        self.__label = label
        self.__vert_info = vert_info
        self.__omic_type = omic_type
        self.__directed = directed
        self.__edges = set()

    def __str__(self) :
        outbound_edges_str = ""
        for edge in self.get_outbound_edges() :
            outbound_edges_str += str(edge) + ", "
        inbound_edges_str = ""
        for edge in self.get_inbound_edges() :
            inbound_edges_str += str(edge) + ", "

        return "Vertex : {0}, Outbounds edges : {1}, Inbounds edges : {2}".format(self.__id, outbound_edges_str, inbound_edges_str)

    def get_outbound_edges(self) :
        if self.__directed == False :
            return self.__edges
        outbound_edges = []
        for edge in self.__edges :
            if edge.get_start_vertex() == self:
                outbound_edges.append(edge)
        return outbound_edges
    
    def get_outbound_edges_by_omic_type(self, omicType, int_type = []) :
            if self.__directed == False :
                return self.__edges
            outbound_edges = []
            for edge in self.__edges :
                if int_type != []:
                    int_info = edge.get_int_info()
                    interaction_type = None
                    if "interaction" in int_info and isinstance(int_info["interaction"], dict):
                        interaction_type = next(iter(int_info["interaction"].values()))
                        if(interaction_type not in int_type):
                            continue
                        # print("Interaction type:", interaction_type)
                if edge.get_start_vertex() == self and edge.get_end_vertex().get_omic_type() == omicType:
                    outbound_edges.append(edge)
            return outbound_edges

    def get_inbound_edges_by_omic_type(self, omicType, int_type = []):
            if self.__directed == False :
                return self.__edges
            inbound_edges = []
            for edge in self.__edges :
                if int_type != []:
                    int_info = edge.get_int_info()
                    interaction_type = None
                    if "interaction" in int_info and isinstance(int_info["interaction"], dict):
                        interaction_type = next(iter(int_info["interaction"].values()))
                        if(interaction_type not in int_type):
                            continue
                if edge.get_end_vertex() == self and edge.get_start_vertex().get_omic_type() == omicType:
                    inbound_edges.append(edge)
            return inbound_edges

    def get_genes_of_protein(self) :
        if self.__directed == False :
            return self.__edges
        outbound_edges = []
        for edge in self.__edges :
            if edge.get_start_vertex() == self :
                outbound_edges.append(edge)
        return outbound_edges

    def get_inbound_edges(self) :
        if self.__directed == False :
            return self.__edges
        inbound_edges = []
        for edge in self.__edges :
            if edge.get_end_vertex() == self :
                inbound_edges.append(edge)
        return inbound_edges

    def get_edges(self) :
        return self.__edges

    def get_id(self):
        return self.__id

    def get_label(self) :
        return self.__label

    def set_label(self, label) :
        self.__label = label

    def get_vert_info(self):
        return self.__vert_info
    def set_vert_info(self, e):
        self.__vert_info.update(e)
    def get_omic_type(self) :
        return self.__omic_type

    def add_edge(self, edge) :
        self.__edges.add(edge)

    def remove_edge(self, edge) :
        if edge in self.__edges :
            self.__edges.remove(edge)
        else :
            raise ValueError("Can not find edge{0} in vertex {1}".format(str(edge), str(self)))

    # Could be modified
    def __eq__(self, other) :
        return self.__id== other.get_id()

    def __hash__(self) :
        return hash(self.get_id())



