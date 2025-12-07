import os
import csv
import re

RESULTS_DIR = "resultados_docagem"

OUTPUT_CSV_FILE = "resumo_docagem.csv"



def parse_vina_log(log_file_path):
   
    try:
        base_name = os.path.basename(log_file_path)

        name_without_ext = os.path.splitext(base_name)[0]
      
        core_name = name_without_ext.rsplit('_log', 1)[0]
        
       
        ligand_name, protein_name = core_name.split('_vs_')

        with open(log_file_path, 'r', errors='ignore') as f: 
            for line in f:
                if line.strip().startswith('1 '):
                    parts = line.split()
                    if len(parts) >= 2:
                        affinity_score = float(parts[1])
                        return protein_name, ligand_name, affinity_score
    except Exception as e:
        print("Erro")
        return None
    
    
def main():
    
    absolute_results_dir = os.path.abspath(RESULTS_DIR)
    print("Iniciando")
    
    all_results = []
    
    for root, dirs, files in os.walk(absolute_results_dir):
        for file in files:
           
           
            if file.endswith((".txt", ".log")) or file.endswith("_log"):
            
                log_file_path = os.path.join(root, file)
                result = parse_vina_log(log_file_path)
                
                if result:
                    all_results.append(result)

    if not all_results:
        print("Nenhum válido ")
        return

    print("processados")
    all_results.sort(key=lambda x: x[2])

    try:
        with open(OUTPUT_CSV_FILE, 'w', newline='') as csvfile:
            writer = csv.writer(csvfile)
            writer.writerow(['Proteina', 'Ligante', 'Afinidade_de_Ligacao (kcal/mol)'])
            writer.writerows(all_results)
        
        print("resultados foram salvos")
        print("Top 5 melhores resultados gerais:")
        for i, res in enumerate(all_results[:5]):
            print(f"  {i+1}. Proteína: {res[0]}, Ligante: {res[1]}, Afinidade: {res[2]} kcal/mol")

    except Exception as e:
        print("ERRO")

if __name__ == "__main__":
    main()