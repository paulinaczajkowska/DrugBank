import xml.etree.ElementTree as ET
import random
import sys

def generate_test_database(sample_file, output_file):
    ns = "http://www.drugbank.ca"
    ET.register_namespace("", ns)
    
    sample_tree = ET.parse(sample_file)
    sample_root = sample_tree.getroot()
    
    all_drugs = sample_root.findall(f"{{{ns}}}drug")
    if len(all_drugs) < 100:
        raise ValueError("Plik sample musi zawierać co najmniej 100 leków.")
    
    sample_drugs = all_drugs[:100]
    
    new_root = ET.Element("drugbank", attrib={
        "version": "5.1",
        "exported-on": "2024-03-14"
    })
    
    for drug in sample_drugs:
        new_root.append(ET.fromstring(ET.tostring(drug)))
    
    total_drugs = 3000
    for i in range(100, total_drugs):
        sample_drug = random.choice(sample_drugs)
        new_drug = ET.fromstring(ET.tostring(sample_drug))
        
        primary_id_elem = new_drug.find(f"{{{ns}}}drugbank-id[@primary='true']")
        if primary_id_elem is not None:
            new_id = f"DB{i+1:05d}"
            primary_id_elem.text = new_id
            
            pathway_drug_elem = new_drug.find(f"{{{ns}}}pathways/{{{ns}}}pathway/{{{ns}}}drugs/{{{ns}}}drug/{{{ns}}}drugbank-id")
            if pathway_drug_elem is not None:
                pathway_drug_elem.text = new_id
        
        new_root.append(new_drug)
        
        if (i+1) % 1000 == 0:
            print(f"Generated {i+1} drugs...")
            sys.stdout.flush()
    
    new_tree = ET.ElementTree(new_root)
    new_tree.write(output_file, encoding="UTF-8", xml_declaration=True)
    print(f"Test database generated and saved to {output_file}")

if __name__ == "__main__":
    sample_file = "data/drugbank_partial.xml"
    output_file = "data/drugbank_partial_and_generated.xml"
    generate_test_database(sample_file, output_file)
