from matplotlib.ticker import MaxNLocator
import pandas as pd
import xml.etree.ElementTree as ET
import networkx as nx
import matplotlib.pyplot as plt

class DrugBankLoader:
    def __init__(self, file_path):
        self.file_path = file_path
        self.root = self.load_xml()
    
    def load_xml(self):
        tree = ET.parse(self.file_path)
        return tree.getroot()
    
    # Task 1
    def extract_drugs(self):
        data = []
        ns = "{http://www.drugbank.ca}"
        
        for drug in self.root.findall(f"{ns}drug"):
            drug_id = drug.find(f"{ns}drugbank-id[@primary='true']").text
            name = drug.find(f"{ns}name").text
            drug_type = drug.get("type")
            description = drug.find(f"{ns}description").text if drug.find(f"{ns}description") is not None else "No data"
            state = drug.find(f"{ns}state").text if drug.find(f"{ns}state") is not None else "No data"
            indication = drug.find(f"{ns}indication").text if drug.find(f"{ns}indication") is not None else "No data"
            mechanism = drug.find(f"{ns}mechanism-of-action").text if drug.find(f"{ns}mechanism-of-action") is not None else "No data"

            food_interactions = set()
            food_interactions_element = drug.find(f"{ns}food-interactions")
            if food_interactions_element is not None:
                for food_interaction in food_interactions_element.findall(f"{ns}food-interaction"):
                    food_interactions.add(food_interaction.text)
            
            food_interactions = " ".join(food_interactions) if food_interactions else "No data"
            
            data.append({
                "Drug ID": drug_id,
                "Name": name,
                "Type": drug_type,
                "Description": description,
                "Dosage Form": state,
                "Indication": indication,
                "Mechanism": mechanism,
                "Food Interactions": food_interactions
            })
        
        df = pd.DataFrame(data)
        df.to_json("output_files/(1)drugs_data.json", orient="records", indent=4, force_ascii=False)
        return df
    
    # Task 2 - data frame
    def extract_synonyms(self):
        data = []
        ns = "{http://www.drugbank.ca}"
        
        for drug in self.root.findall(f"{ns}drug"):
            drug_id = drug.find(f"{ns}drugbank-id").text
            synonyms = drug.find(f"{ns}synonyms")
            if synonyms is not None:
                for synonym in synonyms.findall(f"{ns}synonym"):
                    data.append({"Drug ID": drug_id, "Synonym": synonym.text})
        
        df = pd.DataFrame(data)
        df.to_json("output_files/(2)synonyms_data.json", orient="records", indent=4, force_ascii=False)
        return df
    
    # Task 2 - graph
    def create_synonym_graph(self, drug_id, df):
        G = nx.Graph()

        drug_data = df[df['Drug ID'] == drug_id]

        for _, row in drug_data.iterrows():
            synonym = row['Synonym'].strip()
            G.add_node(synonym)
            
            for _, other_row in drug_data.iterrows():
                other_synonym = other_row['Synonym'].strip()
                if synonym != other_synonym:
                    G.add_edge(synonym, other_synonym)

        plt.figure(figsize=(12, 10))
        pos = nx.spring_layout(G, k=0.3, scale=1, iterations=50)
        nx.draw(G, pos, with_labels=True, node_size=3000, node_color='skyblue', font_size=10, font_weight='bold', edge_color='gray')
        plt.axis('off')
        plt.subplots_adjust(left=0, right=1, top=1, bottom=0)
        plt.title(f"Synonym Graph for DrugBank ID: {drug_id}", fontsize=14)

        # Changing the size of the drawing to ensure that labels do not go outside the figure.
        x_values, y_values = zip(*pos.values())
        plt.xlim(min(x_values) - 0.3, max(x_values) + 0.3)
        plt.ylim(min(y_values) - 0.3, max(y_values) + 0.3)

        plt.savefig("output_images/(2)synonym_graph.png", format="PNG", bbox_inches="tight")
        plt.close()

    # Task 3
    def extract_pharmaceutical_products(self):
        data = []
        ns = "{http://www.drugbank.ca}"

        for drug in self.root.findall(f"{ns}drug"):
            drug_id = drug.find(f"{ns}drugbank-id[@primary='true']").text
            products = drug.find(f"{ns}products")
            
            if products is not None:
                for product in products.findall(f"{ns}product"):
                    product_name = product.find(f"{ns}name").text if product.find(f"{ns}name") is not None else "No data"
                    labeller = product.find(f"{ns}labeller").text if product.find(f"{ns}labeller") is not None else "No data"
                    ndc_product_code = product.find(f"{ns}ndc-product-code").text if product.find(f"{ns}ndc-product-code").text is not None else "No data"
                    dosage_form = product.find(f"{ns}dosage-form").text if product.find(f"{ns}dosage-form") is not None else "No data"
                    route = product.find(f"{ns}route").text if product.find(f"{ns}route") is not None else "No data"
                    strength = product.find(f"{ns}strength").text if product.find(f"{ns}strength") is not None else "No data"
                    country = product.find(f"{ns}country").text if product.find(f"{ns}country") is not None else "No data"
                    source = product.find(f"{ns}source").text if product.find(f"{ns}source") is not None else "No data"

                    data.append({
                        "Drug ID": drug_id,
                        "Product Name": product_name,
                        "Labeller": labeller,
                        "National Drug Code": ndc_product_code,
                        "Dosage Form": dosage_form,
                        "Route": route,
                        "Strength": strength,
                        "Country": country,
                        "Source": source
                    })

        df = pd.DataFrame(data)
        df.to_json("output_files/(3)pharmaceutical_products_data.json", orient="records", indent=4, force_ascii=False)
        return df

    # Task 4
    def extract_pathways(self):
        unique_pathways = set()
        ns = "{http://www.drugbank.ca}"
        
        for drug in self.root.findall(f"{ns}drug"):
            pathways = drug.find(f"{ns}pathways")
            if pathways is not None:
                for pathway in pathways.findall(f"{ns}pathway"):
                    pathway_name = pathway.find(f"{ns}name").text if pathway.find(f"{ns}name") is not None else "No data"
                    unique_pathways.add(pathway_name)
        
        data = [{"Pathway": name} for name in unique_pathways]
        df = pd.DataFrame(data)
        
        df.to_json("output_files/(4)pathways.json", orient="records", indent=4, force_ascii=False)
        
        with open("output_files/(4)unique_pathways_count.txt", "w") as f:
            f.write(f"Total number of unique pathways: {len(unique_pathways)}\n")
        
        return df

    # Task 5 - data frame
    def extract_pathways_and_drugs(self):
        data = []
        ns = "{http://www.drugbank.ca}"
        
        for drug in self.root.findall(f"{ns}drug"):
            pathways = drug.find(f"{ns}pathways")
            
            if pathways is not None:
                for pathway in pathways.findall(f"{ns}pathway"):
                    pathway_name = pathway.find(f"{ns}name").text if pathway.find(f"{ns}name") is not None else "No data"
                    drugs = []
                    drugs_element = pathway.find(f"{ns}drugs")
                    if drugs_element is not None:
                        for drug_info in drugs_element.findall(f"{ns}drug"):
                            drug_name = drug_info.find(f"{ns}name").text if drug_info.find(f"{ns}name") is not None else "No data"
                            drug_id = drug_info.find(f"{ns}drugbank-id").text if drug_info.find(f"{ns}drugbank-id") is not None else "No data"
                            drugs.append({"Drugbank ID": drug_id, "Name": drug_name})
                    
                    data.append({
                        "Pathway": pathway_name,
                        "Drugs": drugs
                    })
        
        df = pd.DataFrame(data)
        df.to_json("output_files/(5)pathways_with_drugs.json", orient="records", indent=4, force_ascii=False)
        
        return df

    # Task 5 - graph
    def create_pathway_drug_graph(self, df):
        G = nx.Graph()

        for _, row in df.iterrows():
            pathway = row["Pathway"]
            drugs = row["Drugs"]
            
            G.add_node(pathway, bipartite=0)
            
            for drug in drugs:
                drug_name = drug["Name"]
                G.add_node(drug_name, bipartite=1)
                G.add_edge(pathway, drug_name)

        # The first element of the tuple (n) is the node itself.
        # The second element (d) is a dictionary containing the attributes of the node.
        pathways_nodes = {n for n, d in G.nodes(data=True) if d["bipartite"] == 0}

        pos = nx.bipartite_layout(G, pathways_nodes)

        plt.figure(figsize=(12, 8))
        nx.draw(G, pos, with_labels=True, node_size=1500, font_size=7, font_weight="bold", node_color=["skyblue" if node in pathways_nodes else "lightgreen" for node in G.nodes], edge_color="gray")

        plt.title("Pathway-Drug Bipartite Graph", fontsize=14)
        plt.savefig("output_images/(5)pathway_drug_graph.png", format="PNG", bbox_inches="tight")
        plt.close()

    # Task 6
    def create_drug_pathway_histogram(self, df_pathways, df_drugs):
        drug_pathway_count = {drug: 0 for drug in df_drugs["Drug ID"].unique()}

        for _, row in df_pathways.iterrows():
            drugs = row["Drugs"]
            for drug in drugs:
                drug_id = drug["Drugbank ID"]
                if drug_id in drug_pathway_count:
                    drug_pathway_count[drug_id] += 1

        drug_count_df = pd.DataFrame(list(drug_pathway_count.items()), columns=["Drug ID", "Pathway Count"])

        plt.figure(figsize=(16, 6))
        plt.bar(drug_count_df["Drug ID"], drug_count_df["Pathway Count"], color="skyblue", edgecolor="black")

        plt.xlabel("ID Leku", fontsize=12)
        plt.ylabel("Liczba Szlaków", fontsize=12)
        plt.title("Histogram liczby szlaków interakcji dla każdego leku", fontsize=14)

        plt.xticks(rotation=90, fontsize=8)

        max_y = max(drug_count_df["Pathway Count"]) + 1
        plt.yticks(range(0, max_y))

        plt.savefig("output_images/(6)drug_pathway_histogram.png", format="PNG", bbox_inches="tight")
        plt.close()

        drug_count_df.to_csv("output_files/(6)drug_pathway_counts.csv", index=False)

        return drug_count_df

    # Task 7
    def extract_drug_targets(self):
        data = []
        ns = "{http://www.drugbank.ca}"
        
        for drug in self.root.findall(f"{ns}drug"): 
            drug_id = drug.find(f"{ns}drugbank-id").text
            targets = drug.find(f"{ns}targets")

            if targets is not None:
                for target in targets.findall(f"{ns}target"):
                    target_id = target.find(f"{ns}id").text if target.find(f"{ns}id") is not None else "No data"
                    source = target.find(f"{ns}polypeptide").get("source") if target.find(f"{ns}polypeptide") is not None else "No data"
                    external_id = target.find(f"{ns}polypeptide").get("id") if target.find(f"{ns}polypeptide") is not None else "No data"
                    
                    polypeptide = target.find(f"{ns}polypeptide")
                    if polypeptide is not None:
                        polypeptide_name = polypeptide.find(f"{ns}name").text if polypeptide.find(f"{ns}name") is not None else "No data"
                        gene_name = polypeptide.find(f"{ns}gene-name").text if polypeptide.find(f"{ns}gene-name") is not None else "No data"

                        external_ids = polypeptide.find(f"{ns}external-identifiers")
                        genatlas_id = "No data"
                        if external_ids is not None:
                            for id in external_ids.findall(f"{ns}external-identifier"):
                                resource = id.find(f"{ns}resource").text
                                if resource == "GenAtlas":
                                    genatlas_id = id.find(f"{ns}identifier").text if external_id.find(f"{ns}identifier") is not None else "No data"

                        chromosome = polypeptide.find(f"{ns}chromosome-location").text if polypeptide.find(f"{ns}chromosome-location") is not None else "No data"
                        cell_location = polypeptide.find(f"{ns}cellular-location").text if polypeptide.find(f"{ns}cellular-location") is not None else "No data"
                    else:
                        external_id = "No data"
                        polypeptide_name = "No data"
                        gene_name = "No data"
                        genatlas_id = "No data"
                        chromosome = "No data"
                        cell_location = "No data"
                    
                    data.append({
                        "Drug ID": drug_id,
                        "Target ID": target_id,
                        "Source": source,
                        "External ID": external_id,
                        "Polypeptide Name": polypeptide_name,
                        "Gene Name": gene_name,
                        "GenAtlas ID": genatlas_id,
                        "Chromosome": chromosome,
                        "Cellular Location": cell_location
                    })
        
        df = pd.DataFrame(data)
        df.to_json("output_files/(7)drug_targets.json", orient="records", indent=4, force_ascii=False)

        return df

    # Task 8
    def create_target_cellular_location_pie(self, df_targets):
        location_counts = df_targets[df_targets["Cellular Location"] != "No data"]["Cellular Location"].value_counts()

        threshold = 0.02 * location_counts.sum()
        grouped_data = location_counts.copy()
        grouped_data[location_counts < threshold] = 0

        if (grouped_data == 0).sum() > 0:
            grouped_data = grouped_data[grouped_data > 0]
            grouped_data["Inne"] = location_counts[location_counts < threshold].sum()

        fig, ax = plt.subplots(figsize=(10, 7))
        
        wedges, texts, autotexts = ax.pie(
            grouped_data, 
            autopct='%1.1f%%', 
            pctdistance=0.75,
            colors=plt.cm.Paired.colors, 
            startangle=140, 
            wedgeprops={'edgecolor': 'black'}
        )

        ax.legend(wedges, grouped_data.index, title="Lokalizacja w komórce", loc="center left", bbox_to_anchor=(1, 0.5))

        plt.title("Procentowe występowanie targetów w różnych częściach komórki", fontsize=14)

        plt.savefig("output_images/(8)target_cellular_location_pie.png", format="PNG", dpi=300, bbox_inches='tight')
        plt.close()

    # Task 9 - data frame
    def extract_drug_statuses(self):
        data = []
        ns = "{http://www.drugbank.ca}"

        for drug in self.root.findall(f"{ns}drug"):
            drug_id = drug.find(f"{ns}drugbank-id").text if drug.find(f"{ns}drugbank-id") is not None else "No data"
            name = drug.find(f"{ns}name").text if drug.find(f"{ns}name") is not None else "No data"

            groups_element = drug.find(f"{ns}groups")
            statuses = set()
            if groups_element is not None:
                for group in groups_element.findall(f"{ns}group"):
                    statuses.add(group.text.lower())

            data.append({
                "Drug ID": drug_id,
                "Drug Name": name,
                "Approved": "approved" in statuses,
                "Withdrawn": "withdrawn" in statuses,
                "Experimental": "experimental" in statuses or "investigational" in statuses,
                "Veterinary": "veterinary" in statuses
            })

        df_status = pd.DataFrame(data)

        df_status.to_json("output_files/(9)drug_statuses.json", orient="records", indent=4, force_ascii=False)

        return df_status

    # Task 9 - graph
    def plot_drug_status_pie(self, df_status):
        """Tworzy wykres kołowy prezentujący liczbę leków w różnych statusach."""

        # Liczenie leków w każdej kategorii
        status_counts = {
            "Approved": df_status["Approved"].sum(),
            "Withdrawn": df_status["Withdrawn"].sum(),
            "Experimental": df_status["Experimental"].sum(),
            "Veterinary": df_status["Veterinary"].sum(),
        }

        # Utworzenie wykresu
        fig, ax = plt.subplots(figsize=(8, 6))
        wedges, texts, autotexts = ax.pie(
            status_counts.values(),
            labels=status_counts.keys(),
            autopct='%1.1f%%',
            colors=["green", "red", "blue", "orange"],
            startangle=140,
            wedgeprops={'edgecolor': 'black'}
        )

        # Tytuł
        plt.title("Procentowy podział leków według statusu", fontsize=14)

        # Zapis wykresu
        plt.savefig("output_images/(9)drug_status_pie.png", format="PNG", dpi=300, bbox_inches='tight')
        plt.close()

        return status_counts

    # Task 9 - number
    def count_approved_not_withdrawn(self, df_status):
        approved_not_withdrawn = df_status[(df_status["Approved"]) & (~df_status["Withdrawn"])].shape[0]

        with open("output_files/(9)approved_not_withdrawn.txt", "w") as file:
            file.write(f"Liczba zatwierdzonych leków, które nie zostały wycofane: {approved_not_withdrawn}\n")

        return approved_not_withdrawn

    # Task 10
    def interactions_with_other_drugs(self):
        data = []
        ns = "{http://www.drugbank.ca}"

        for drug in self.root.findall(f"{ns}drug"):
            drug_id = drug.find(f"{ns}drugbank-id").text if drug.find(f"{ns}drugbank-id") is not None else "No data"
            name = drug.find(f"{ns}name").text if drug.find(f"{ns}name") is not None else "No data"

            drug_interactions = drug.find(f"{ns}drug-interactions")
            if drug_interactions is not None:
                for drug_interaction in drug_interactions.findall(f"{ns}drug-interaction"):
                    interaction_drug_id = drug_interaction.find(f"{ns}drugbank-id").text if drug_interaction.find(f"{ns}drugbank-id") is not None else "No data"
                    interaction_name = drug_interaction.find(f"{ns}name").text if drug_interaction.find(f"{ns}name") is not None else "No data"
                    description = drug_interaction.find(f"{ns}description").text if drug_interaction.find(f"{ns}description") is not None else "No data"

                data.append({
                    "Drug ID": drug_id,
                    "Drug Name": name,
                    "Interaction Drug ID": interaction_drug_id,
                    "Interaction Drug Name": interaction_name,
                    "Description": description
                })

        df_status = pd.DataFrame(data)

        df_status.to_json("output_files/(10)interactions_with_other_drugs.json", orient="records", indent=4, force_ascii=False)

        return df_status

    # Task 11
    def create_three_part_graph_for_gene(self, chosen_gene, df_targets, df_products, df_drugs):
        filtered_targets = df_targets[df_targets["Gene Name"] == chosen_gene]
        if filtered_targets.empty:
            print(f"Brak danych dla genu: {chosen_gene}")
            return

        G = nx.DiGraph()
        
        gene_node = chosen_gene
        G.add_node(gene_node, type="Gene")
        
        unique_drug_ids = filtered_targets["Drug ID"].unique()
        for drug_id in unique_drug_ids:
            drug_info = df_drugs[df_drugs["Drug ID"] == drug_id]
            if drug_info.empty:
                continue
            active_substance = drug_info.iloc[0]["Name"]
            G.add_node(active_substance, type="Active Substance")
            G.add_edge(gene_node, active_substance, relationship="interacts with")
            
            drug_products = df_products[df_products["Drug ID"] == drug_id]
            for _, prod_row in drug_products.iterrows():
                product_name = prod_row.get("Product Name", "Nieznany produkt")
                G.add_node(product_name, type="Product")
                G.add_edge(active_substance, product_name, relationship="present in")
        
        isolates = list(nx.isolates(G))
        if isolates:
            G.remove_nodes_from(isolates)
        
        prelim_edges = []
        for u, v, data in G.edges(data=True):
            prelim_edges.append((u, v, data))
        
        drawn_nodes = set()
        for u, v, _ in prelim_edges:
            drawn_nodes.add(u)
            drawn_nodes.add(v)
        G_sub = G.subgraph(drawn_nodes).copy()
        
        def assign_positions(nodes, x_coord):
            pos_dict = {}
            n = len(nodes)
            for i, node in enumerate(sorted(nodes)):
                y = 0.9 - i * (0.8 / (n - 1)) if n > 1 else 0.5
                pos_dict[node] = (x_coord, y)
            return pos_dict

        gene_nodes = [node for node, data in G_sub.nodes(data=True) if data.get("type") == "Gene"]
        active_nodes = [node for node, data in G_sub.nodes(data=True) if data.get("type") == "Active Substance"]
        product_nodes = [node for node, data in G_sub.nodes(data=True) if data.get("type") == "Product"]
        
        pos = {}
        pos.update(assign_positions(gene_nodes, 1))
        pos.update(assign_positions(active_nodes, 2))
        pos.update(assign_positions(product_nodes, 3))

        final_edges = []
        for u, v, data in G_sub.edges(data=True):
            x_u, _ = pos[u]
            x_v, _ = pos[v]
            if abs(x_u - x_v) == 1:
                final_edges.append((u, v, data))
        
        drawn_nodes_final = set()
        for u, v, _ in final_edges:
            drawn_nodes_final.add(u)
            drawn_nodes_final.add(v)
        G_final = G_sub.subgraph(drawn_nodes_final).copy()
        
        gene_nodes_final = [node for node, data in G_final.nodes(data=True) if data.get("type") == "Gene"]
        active_nodes_final = [node for node, data in G_final.nodes(data=True) if data.get("type") == "Active Substance"]
        product_nodes_final = [node for node, data in G_final.nodes(data=True) if data.get("type") == "Product"]
        pos_final = {}
        pos_final.update(assign_positions(gene_nodes_final, 1))
        pos_final.update(assign_positions(active_nodes_final, 2))
        pos_final.update(assign_positions(product_nodes_final, 3))
        
        final_edges = [(u, v, data) for u, v, data in final_edges if u in G_final and v in G_final]
        
        node_colors = []
        for node in G_final.nodes():
            node_type = G_final.nodes[node].get("type")
            if node_type == "Gene":
                node_colors.append("orange")
            elif node_type == "Active Substance":
                node_colors.append("green")
            elif node_type == "Product":
                node_colors.append("blue")
            else:
                node_colors.append("gray")
        
        plt.figure(figsize=(12, 25))
        nx.draw_networkx_nodes(G_final, pos_final, node_size=2000, node_color=node_colors, alpha=0.9)
        nx.draw_networkx_labels(
            G_final,
            pos_final,
            font_size=12,
            font_weight="bold",
            bbox=dict(facecolor='white', edgecolor='black', pad=0.2)
        )
        nx.draw_networkx_edges(G_final, pos_final, edgelist=final_edges, width=2, arrowstyle='->', arrowsize=20)
        edge_labels = {(u, v): data["relationship"] for u, v, data in final_edges}
        nx.draw_networkx_edge_labels(G_final, pos_final, edge_labels=edge_labels, font_color="darkred", font_size=10)
        
        plt.title(f"Interakcje genu {chosen_gene} z substancjami leczniczymi i produktami", fontsize=16)
        plt.xlim(0.5, 3.5)
        plt.axis("off")
        plt.savefig(f"output_images/(11){chosen_gene}_three_part_graph.png", format="PNG", bbox_inches="tight")

    # Task 12 - data frame
    def count_articles_per_drug(self):
        ns = "{http://www.drugbank.ca}"
        data = []
        
        for drug in self.root.findall(f"{ns}drug"):
            drug_id_elem = drug.find(f"{ns}drugbank-id[@primary='true']")
            if drug_id_elem is not None:
                drug_id = drug_id_elem.text
            else:
                continue
            
            articles_elem = drug.find(f"{ns}general-references/{ns}articles")
            if articles_elem is not None:
                article_count = len(articles_elem.findall(f"{ns}article"))
            else:
                article_count = 0
            
            data.append({
                "Drug ID": drug_id,
                "Article Count": article_count
            })
        
        return pd.DataFrame(data)
    
    # Task 12 - graph
    def create_article_histogram(self, df):        
        plt.figure(figsize=(12, 6))
        plt.bar(df["Drug ID"], df["Article Count"], color="skyblue", edgecolor="black")
        plt.xlabel("Drug ID", fontsize=12)
        plt.ylabel("Liczba artykułów", fontsize=12)
        plt.title("Liczba artykułów dla każdego leku", fontsize=14)
        plt.xticks(rotation=90, fontsize=8)
        plt.tight_layout()
        ax = plt.gca()
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        plt.savefig("output_images/(12)drug_article_histogram.png", format="PNG", bbox_inches="tight")



if __name__ == "__main__":
    loader = DrugBankLoader("data/drugbank_partial.xml")
    df_drugs = loader.extract_drugs()
    df_synonyms = loader.extract_synonyms()
    loader.create_synonym_graph('DB00001', df_synonyms)
    df_pharmaceutical_products = loader.extract_pharmaceutical_products()
    df_pathways = loader.extract_pathways()
    df_pathways_and_drugs = loader.extract_pathways_and_drugs()
    loader.create_pathway_drug_graph(df_pathways_and_drugs)
    df_drug_count = loader.create_drug_pathway_histogram(df_pathways_and_drugs, df_drugs)
    df_drug_targets = loader.extract_drug_targets()
    loader.create_target_cellular_location_pie(df_drug_targets)
    df_drug_statuses = loader.extract_drug_statuses()
    loader.plot_drug_status_pie(df_drug_statuses)
    loader.count_approved_not_withdrawn(df_drug_statuses)
    df_interactions_with_other_drugs = loader.interactions_with_other_drugs()
    loader.create_three_part_graph_for_gene("F2", df_drug_targets, df_pharmaceutical_products, df_drugs)
    df_articles = loader.count_articles_per_drug()
    loader.create_article_histogram(df_articles)