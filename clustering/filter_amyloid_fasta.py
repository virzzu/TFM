# Use: python filter_amyloid_fasta.py <resultados.tsv> <input.fasta> <output.fasta>
import pandas as pd
from Bio import SeqIO
import sys

def filter_fasta_by_amyloid(tsv_path, input_fasta, output_fasta):
    # 1. Cargar el TSV y filtrar los positivos
    print(f"Leyendo clasificación desde {tsv_path}...")
    df = pd.read_csv(tsv_path, sep='\t')
    
    # Asumiendo que las columnas se llaman 'Proteina_ID' y 'Clasificacion'
    # Ajusta los nombres si son distintos en tu archivo
    positive_ids = set(df[df['Clasificacion'] == 'Si']['Proteina_ID'])
    
    print(f"Total de proteínas candidatas: {len(positive_ids)}")

    # 2. Parsear el FASTA y escribir solo los aciertos
    # Usamos un generador para mantener bajo el uso de memoria RAM
    count = 0
    with open(output_fasta, "w") as out_handle:
        # SeqIO.parse lee la secuencia una a una (iterador)
        for record in SeqIO.parse(input_fasta, "fasta"):
            # Comparamos el ID del FASTA con nuestro set de positivos
            if record.id in positive_ids:
                SeqIO.write(record, out_handle, "fasta")
                count += 1
    
    print(f"¡Proceso terminado! Se han escrito {count} secuencias en {output_fasta}")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Use: python filter_amyloid_fasta.py <resultados.tsv> <input.fasta> <output.fasta>")
    else:
        filter_fasta_by_amyloid(sys.argv[1], sys.argv[2], sys.argv[3])