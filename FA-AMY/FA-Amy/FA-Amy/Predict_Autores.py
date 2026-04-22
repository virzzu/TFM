import os
import torch
import numpy as np
import pandas as pd
import torch.nn as nn
import torch.nn.functional as F

# Desactivamos la camisa de fuerza para CUDA 13
torch.use_deterministic_algorithms(False, warn_only=False)
torch.backends.cudnn.deterministic = False
torch.backends.cudnn.benchmark = True

# ==========================================
# 1. ARQUITECTURA DE LA RED
# ==========================================
class ResidualBlock(nn.Module):
    def __init__(self, in_channels, out_channels, kernel_size, dilation):
        super().__init__()
        self.conv1 = nn.Conv1d(in_channels, out_channels, kernel_size, padding=(kernel_size - 1) * dilation // 2, dilation=dilation)
        self.relu = nn.ReLU()
        self.norm = nn.GroupNorm(num_groups=1, num_channels=out_channels)
        self.downsample = nn.Conv1d(in_channels, out_channels, kernel_size=1) if in_channels != out_channels else nn.Identity()
    def forward(self, x):
        res = self.downsample(x)
        x = self.conv1(x)
        x = self.relu(x)
        x = self.norm(x)
        return x + res

class TCNBlock(nn.Module):
    def __init__(self, input_dim, num_channels, kernel_size=5):
        super().__init__()
        layers = []
        for i, out_channels in enumerate(num_channels):
            dilation = 2 ** i
            layers.append(ResidualBlock(input_dim if i == 0 else num_channels[i - 1], out_channels, kernel_size, dilation))
        self.network = nn.Sequential(*layers)
    def forward(self, x):
        return self.network(x)

class BiTCN(nn.Module):
    def __init__(self, input_dim, num_channels, kernel_size=5, merge_mode='concat'):
        super().__init__()
        self.forward_tcn = TCNBlock(input_dim, num_channels, kernel_size)
        self.backward_tcn = TCNBlock(input_dim, num_channels, kernel_size)
        self.merge_mode = merge_mode
    def forward(self, x):
        x_rev = torch.flip(x, dims=[-1])
        out_fwd = self.forward_tcn(x)
        out_bwd = self.backward_tcn(x_rev)
        out_bwd = torch.flip(out_bwd, dims=[-1])
        return torch.cat([out_fwd, out_bwd], dim=1)

class MultiHeadSelfAttention(nn.Module):
    def __init__(self, input_dim, num_heads=4):
        super().__init__()
        self.num_heads = num_heads
        self.head_dim = input_dim // num_heads
        self.q_proj = nn.Linear(input_dim, input_dim)
        self.k_proj = nn.Linear(input_dim, input_dim)
        self.v_proj = nn.Linear(input_dim, input_dim)
        self.out_proj = nn.Linear(input_dim, input_dim)
        self.scale = self.head_dim ** -0.5
    def forward(self, x):
        B, L, D = x.size()
        Q = self.q_proj(x).view(B, L, self.num_heads, self.head_dim).transpose(1, 2)
        K = self.k_proj(x).view(B, L, self.num_heads, self.head_dim).transpose(1, 2)
        V = self.v_proj(x).view(B, L, self.num_heads, self.head_dim).transpose(1, 2)
        attn_scores = torch.matmul(Q, K.transpose(-2, -1)) * self.scale
        attn_weights = torch.softmax(attn_scores, dim=-1)
        attn_output = torch.matmul(attn_weights, V)
        out = attn_output.transpose(1, 2).contiguous().view(B, L, D)
        return self.out_proj(out)

class LIA1D(nn.Module):
    def __init__(self, channels, f=16):
        super().__init__()
        self.conv1 = nn.Conv1d(channels, f, kernel_size=1)
        self.softpool = nn.AvgPool1d(kernel_size=7, stride=3, padding=0)
        self.conv2 = nn.Conv1d(f, f, kernel_size=3, stride=2, padding=1)
        self.conv3 = nn.Conv1d(f, channels, kernel_size=3, padding=1)
        self.sigmoid = nn.Sigmoid()
        self.gate = nn.Sequential(nn.Sigmoid())
        kernel = torch.ones(3) / 3.0
        self.register_buffer('smooth_kernel', kernel.view(1, 1, 3))
    def forward(self, x):
        x = x.transpose(1, 2)
        g = self.gate(x[:, :1])
        w = self.conv1(x)
        w = self.softpool(w)
        w = self.conv2(w)
        w = self.conv3(w)
        w = self.sigmoid(w)
        w = F.interpolate(w, size=x.size(2), mode='nearest')
        w = F.conv1d(w, self.smooth_kernel.repeat(w.size(1), 1, 1), padding=1, groups=w.size(1))
        out = x * w * g
        return out.transpose(1, 2)

class FAAmyModule(nn.Module):
    def __init__(self):
        super().__init__()
        self.bitcn = BiTCN(input_dim=1152, num_channels=[512, 256, 64], kernel_size=5)
        self.fc1 = nn.Linear(256, 128)
        self.fc2 = nn.Linear(128, 64)
        self.fc3 = nn.Linear(64, 16)
        self.fc4 = nn.Linear(16, 1)
        self.drop = nn.Dropout(0.3)
        self.att1 = MultiHeadSelfAttention(input_dim=128, num_heads=4)
        self.att2 = LIA1D(128, f=64)
        self.relu = nn.LeakyReLU()
    def forward(self, prot0):
        prot2 = self.bitcn(prot0.permute(0, 2, 1)).permute(0, 2, 1)
        atten1 = self.att1(prot2)
        atten2 = self.att2(prot2)
        fused = 0.5 * atten1 + 0.5 * atten2
        pooled = torch.mean(prot2 + fused, dim=1)
        x = self.drop(self.relu(self.fc2(pooled)))
        x = self.drop(self.relu(self.fc3(x)))
        return self.fc4(x)

# ==========================================
# 2. EVALUACIÓN DETALLADA DEL DATASET
# ==========================================
def destripar_dataset_autores():
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    base_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Rutas
    model_path = os.path.join(base_dir, "..", "Model-saved", "final_best_model.pth")
    pos_data_path = os.path.join(base_dir, "..", "Dataset", "Benchmark_dataset", "esmc_pos_test.npy")
    neg_data_path = os.path.join(base_dir, "..", "Dataset", "Benchmark_dataset", "esmc_neg_test.npy")

    print(f"🧠 Cargando modelo desde: {model_path}...")
    model = FAAmyModule().to(device)
    model.load_state_dict(torch.load(model_path, map_location=device))
    model.eval()

    print("📊 Cargando datos de test de los autores...")
    pos_test = np.load(pos_data_path)
    neg_test = np.load(neg_data_path)
    
    resultados = []

    def analizar_lote(datos, etiqueta_real, nombre_grupo):
        print(f"🔍 Analizando {len(datos)} proteínas del grupo: {nombre_grupo}")
        with torch.no_grad():
            for i in range(len(datos)):
                prot_tensor = torch.tensor(datos[i], dtype=torch.float).unsqueeze(0).to(device)
                raw_output = model(prot_tensor)
                probabilidad = torch.sigmoid(raw_output).item()
                
                # Definir si la IA acertó o falló
                prediccion_binaria = 1 if probabilidad >= 0.5 else 0
                acierto = "✅ SÍ" if prediccion_binaria == etiqueta_real else "❌ NO"
                
                resultados.append({
                    "ID_Original": f"{nombre_grupo}_{i+1}",
                    "Realidad (Biológica)": "Amiloide (1)" if etiqueta_real == 1 else "No Amiloide (0)",
                    "Probabilidad_IA": f"{probabilidad * 100:.2f}%",
                    "Prediccion_IA": "Amiloide" if prediccion_binaria == 1 else "No Amiloide",
                    "¿Acertó la IA?": acierto
                })

    # Procesar positivos (1) y negativos (0)
    analizar_lote(pos_test, etiqueta_real=1, nombre_grupo="Positiva")
    analizar_lote(neg_test, etiqueta_real=0, nombre_grupo="Negativa")

    # Guardar Excel/CSV
    df_resultados = pd.DataFrame(resultados)
    output_csv = "Resultados_Dataset_Autores.csv"
    df_resultados.to_csv(output_csv, index=False)
    
    print("\n=======================================================")
    print(f"¡Análisis completado! Archivo generado: {output_csv}")
    print(f"Proteínas totales analizadas: {len(pos_test) + len(neg_test)}")
    print("=======================================================\n")

if __name__ == "__main__":
    destripar_dataset_autores()
