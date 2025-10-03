import pytest
from main import DrugBankLoader

SAMPLE_XML = '''<?xml version="1.0" encoding="UTF-8"?>
<drugbank xmlns="http://www.drugbank.ca" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
    <drug type="biotech" created="2005-06-13" updated="2024-01-02">
        <drugbank-id primary="true">DB00001</drugbank-id>
        <drugbank-id>BTD00024</drugbank-id>
        <name>TestDrug</name>
        <description>Test description</description>
        <state>solid</state>
        <indication>Test indication</indication>
        <mechanism-of-action>Test mechanism</mechanism-of-action>
        <food-interactions>
            <food-interaction>TestFood</food-interaction>
        </food-interactions>
        <groups>
            <group>approved</group>
        </groups>
        <synonyms>
            <synonym>Synonym1</synonym>
            <synonym>Synonym2</synonym>
        </synonyms>
        <products>
            <product>
                <name>Product1</name>
                <labeller>Lab1</labeller>
                <ndc-product-code>12345</ndc-product-code>
                <dosage-form>Tablet</dosage-form>
                <route>Oral</route>
                <strength>10mg</strength>
                <country>USA</country>
                <source>Source1</source>
            </product>
        </products>
        <pathways>
            <pathway>
                <name>Pathway1</name>
                <drugs>
                    <drug>
                        <drugbank-id>DB00001</drugbank-id>
                        <name>TestDrug</name>
                    </drug>
                </drugs>
            </pathway>
        </pathways>
        <targets>
            <target>
                <id>T1</id>
                <actions>
                    <action>inhibitor</action>
                </actions>
                <polypeptide id="P00001" source="Swiss-Prot">
                    <name>TestProtein</name>
                    <gene-name>F2</gene-name>
                    <chromosome-location>11</chromosome-location>
                    <cellular-location>Secreted</cellular-location>
                    <external-identifiers>
                        <external-identifier>
                            <resource>GenAtlas</resource>
                            <identifier>HGNC:1234</identifier>
                        </external-identifier>
                    </external-identifiers>
                </polypeptide>
            </target>
        </targets>
        <drug-interactions>
            <drug-interaction>
                <drugbank-id>DB00002</drugbank-id>
                <name>InteractionDrug</name>
                <description>Test interaction</description>
            </drug-interaction>
        </drug-interactions>
        <general-references>
            <articles>
                <article>
                    <ref-id>A1</ref-id>
                    <pubmed-id>123456</pubmed-id>
                    <citation>Test citation 1</citation>
                </article>
                <article>
                    <ref-id>A2</ref-id>
                    <pubmed-id>789012</pubmed-id>
                    <citation>Test citation 2</citation>
                </article>
            </articles>
            <textbooks/>
            <links/>
            <attachments/>
        </general-references>
    </drug>
</drugbank>
'''

# Fixture zapisująca SAMPLE_XML do tymczasowego pliku
@pytest.fixture
def sample_xml_file(tmp_path):
    file_path = tmp_path / "test_drugbank.xml"
    file_path.write_text(SAMPLE_XML, encoding="utf-8")
    return str(file_path)

def test_load_xml(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    root = loader.load_xml()
    # Sprawdzamy, czy korzeń ma tag "drugbank" z odpowiednią przestrzenią nazw
    assert root.tag == "{http://www.drugbank.ca}drugbank"

def test_extract_drugs(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.extract_drugs()
    # Powinien być jeden lek
    assert len(df) == 1
    assert df.iloc[0]["Drug ID"] == "DB00001"
    assert df.iloc[0]["Name"] == "TestDrug"
    assert df.iloc[0]["Mechanism"] == "Test mechanism"

def test_extract_synonyms(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.extract_synonyms()
    # Oczekujemy 2 wpisów w DataFrame (Synonym1, Synonym2)
    assert len(df) == 2
    synonyms = df["Synonym"].tolist()
    assert "Synonym1" in synonyms
    assert "Synonym2" in synonyms

def test_create_synonym_graph(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df_synonyms = loader.extract_synonyms()
    # Funkcja rysująca grafikę – sprawdzamy, czy wykonuje się bez błędów
    loader.create_synonym_graph("DB00001", df_synonyms)

def test_extract_pharmaceutical_products(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.extract_pharmaceutical_products()
    # Oczekujemy jednego produktu
    assert len(df) == 1
    assert df.iloc[0]["Product Name"] == "Product1"
    assert df.iloc[0]["Labeller"] == "Lab1"

def test_extract_pathways(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.extract_pathways()
    # Oczekujemy, że ścieżka "Pathway1" zostanie wyekstrahowana
    assert len(df) == 1
    assert "Pathway1" in df["Pathway"].tolist()

def test_extract_pathways_and_drugs(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.extract_pathways_and_drugs()
    # Oczekujemy jednej ścieżki zawierającej przynajmniej jeden lek
    assert len(df) == 1
    drugs = df.iloc[0]["Drugs"]
    assert len(drugs) >= 1
    # Sprawdzamy, czy nazwa leku jest "TestDrug"
    assert any(drug["Name"] == "TestDrug" for drug in drugs)

def test_create_pathway_drug_graph(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.extract_pathways_and_drugs()
    # Funkcja tworzy grafikę – sprawdzamy, czy wykonuje się bez błędów
    loader.create_pathway_drug_graph(df)

def test_create_drug_pathway_histogram(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df_drugs = loader.extract_drugs()
    df_pathways = loader.extract_pathways_and_drugs()
    df_hist = loader.create_drug_pathway_histogram(df_pathways, df_drugs)
    # Sprawdzamy, czy DataFrame zawiera kolumnę "Drug ID" i "Pathway Count"
    assert "Drug ID" in df_hist.columns
    assert "Pathway Count" in df_hist.columns

def test_extract_drug_targets(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.extract_drug_targets()
    # Oczekujemy jednego wiersza z targetem
    assert len(df) == 1
    assert df.iloc[0]["Gene Name"] == "F2"
    assert df.iloc[0]["Polypeptide Name"] == "TestProtein"

def test_create_target_cellular_location_pie(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df_targets = loader.extract_drug_targets()
    # Funkcja powinna wykonać się bez błędów
    loader.create_target_cellular_location_pie(df_targets)

def test_extract_drug_statuses(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.extract_drug_statuses()
    # Oczekujemy jednego wiersza; sprawdzamy nazwę i status Approved
    assert len(df) == 1
    assert df.iloc[0]["Drug Name"] == "TestDrug"
    assert df.iloc[0]["Approved"] == True
    assert df.iloc[0]["Withdrawn"] == False
    assert df.iloc[0]["Experimental"] == False
    assert df.iloc[0]["Veterinary"] == False

def test_plot_drug_status_pie(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df_status = loader.extract_drug_statuses()
    # Funkcja tworzy wykres kołowy – sprawdzamy, czy wykonuje się bez błędów
    loader.plot_drug_status_pie(df_status)

def test_count_approved_not_withdrawn(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df_status = loader.extract_drug_statuses()
    count = loader.count_approved_not_withdrawn(df_status)
    # W SAMPLE_XML mamy jeden approved lek, więc count powinien wynosić 1
    assert count == 1

def test_interactions_with_other_drugs(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.interactions_with_other_drugs()
    # Oczekujemy jednego wiersza z interakcją
    assert len(df) == 1
    assert df.iloc[0]["Interaction Drug Name"] == "InteractionDrug"
    assert df.iloc[0]["Description"] == "Test interaction"

def test_create_three_part_graph_for_gene(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df_targets = loader.extract_drug_targets()  
    df_products = loader.extract_pharmaceutical_products()  
    df_drugs = loader.extract_drugs()
    # Funkcja powinna wykonać się bez błędów
    loader.create_three_part_graph_for_gene("F2", df_targets, df_products, df_drugs)

def test_count_articles_per_drug(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.count_articles_per_drug()
    assert len(df) == 1
    assert df.iloc[0]["Drug ID"] == "DB00001"
    # W SAMPLE_XML są dwa artykuły
    assert df.iloc[0]["Article Count"] == 2

def test_create_article_histogram(sample_xml_file):
    loader = DrugBankLoader(sample_xml_file)
    df = loader.count_articles_per_drug()
    # Funkcja tworzy wykres – sprawdzamy, czy wykonuje się bez błędów
    loader.create_article_histogram(df)
