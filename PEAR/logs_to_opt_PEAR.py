import os
import re
import pandas as pd

# 1. Configura la carpeta donde tienes tus archivos de log (.txt o .log)
log_directory = './mis_logs_pear' 
output_csv = 'resumen_pear.csv'

results = []

# Expresión regular para extraer los datos
# Busca la línea de "Assembled reads" y extrae el número y el porcentaje
regex_assembled = r"Assembled reads \.*: ([\d,]+) \s*\[ ([\d\.]+)% \]"
regex_total = r"Total number of pairs \.*: ([\d,]+)"

for filename in os.listdir(log_directory):
    if filename.endswith(".txt") or filename.endswith(".log"):
        path = os.path.join(log_directory, filename)
        
        with open(path, 'r') as f:
            content = f.read()
            
            total_m = re.search(regex_total, content)
            assembled_m = re.search(regex_assembled, content)
            
            if total_m and assembled_m:
                total_pairs = int(total_m.group(1).replace(',', ''))
                assembled_count = int(assembled_m.group(1).replace(',', ''))
                assembled_percent = float(assembled_m.group(2))
                
                results.append({
                    'Sample': filename,
                    'Total_Pairs': total_pairs,
                    'Assembled_Count': assembled_count,
                    'Assembled_Percent': assembled_percent
                })

# Crear DataFrame y guardar
df = pd.DataFrame(results)
df.to_csv(output_csv, index=False)

print(f"Procesadas {len(df)} muestras.")
print(df.describe()) # Muestra estadísticas rápidas (media, min, max)