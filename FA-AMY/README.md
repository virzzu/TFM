
# 🧬 FA-Amy-ESM: Optimized Protein Amyloid Prediction Pipeline

[![Python 3.11+](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/downloads/)
[![PyTorch 2.6](https://img.shields.io/badge/PyTorch-EE4C2C?logo=pytorch&logoColor=white)](https://pytorch.org/get-started/locally/)
[![CUDA 13.0](https://img.shields.io/badge/CUDA-13.0-green.svg)](https://developer.nvidia.com/cuda-toolkit)

This repository contains a high-performance bioinformatics pipeline for the probabilistic classification of amyloidogenic protein sequences. Developed as part of a **Master's Thesis**, this project integrates Meta AI’s **ESM-C (esmc_600m)** language model with the **FA-Amy** neural network architecture.

---

## 🌟 Key Features

* **Memory-Aware Embedding Extraction:** ESM extraction is forced to CPU to handle 600M parameter models without triggering Out-of-Memory (OOM) errors on low-VRAM GPUs.
* **Data Integrity Sync:** Custom logic ensures that `.npy` feature tensors are perfectly paired with their original FASTA headers, preserving metadata.
* **CUDA 13 Compatibility:** Bypasses "Illegal Instruction" errors in modern environments by disabling legacy deterministic modes.

---

## 🏗️ System Architecture & Hardware

The pipeline is tailored to the following hardware specifications:

| Component | Specification | Deployment Role |
| :--- | :--- | :--- |
| **GPU** | NVIDIA Quadro P620 (2GB VRAM) | Neural Network Inference (`FA-Amy`) |
| **CPU/RAM** | 64-core / 61GB Free RAM | **ESM-C** Feature Extraction |
| **CUDA** | Version 13.0 | Modern driver stack support |
| **OS** | Linux | Server-side background execution |

---

## 🛠️ Pipeline Workflow

The process is divided into two distinct steps to maximize resource efficiency:

### 1. Feature Extraction (`ESM_embedding.py`)
Due to the size of the `esmc_600m` model, this script uses the system's 61GB of RAM.
* **Model:** `esmc_600m` (Meta AI).
* **Device:** `torch.device("cpu")`.
* **Output:** High-dimensional embeddings stored in `.npy` format.
### 2. Model training (`Train.py`)


### 3. Probabilistic Classification (`Predict.py`)
This stage runs the `FA-Amy` model on the GPU.
* **Stability Fix:** To ensure compatibility with CUDA 13 and prevent crashes, deterministic algorithms are disabled:
    ```python
    torch.use_deterministic_algorithms(False)
    cudnn.deterministic = False
    ```
* **Metadata Pairing:** The script reads the original `.fasta` and the `.npy` file in parallel to ensure every probability is correctly assigned to its genomic ID.

---

## 🚀 Installation & Usage

1.  **Clone the repository:**
    ```bash
    git clone [https://github.com/your-username/FA-Amy-ESM.git](https://github.com/your-username/FA-Amy-ESM.git)
    cd FA-Amy-ESM
    ```
2. **Environment Setup**
    Create a dedicated Conda environment to ensure compatibility with CUDA 13 and Torch 2.2+.
    ```bash
    # Create environment
    conda create -n fa-amy-env python 3.11 -y
    conda activate fa-amy-env

    # Install core dependencies
    pip install torch=2.6.0 torchvision torchaudio --index-url https://download.pytorch.org/whl/cu121
    pip install esm httpx
    ```

2.  **Generate Embeddings (Background execution recommended):**
    Note on ESM-C Weights: Ensure you have downloaded the (esmc_600m weights)[https://huggingface.co/EvolutionaryScale/esmc-600m-2024-12]. In `ESM_embedding.py`, verify that the path to the weights is correctly set in script.

    ```bash
    python3 ESM_embedding.py ./dataset/my_sequences.fasta
    ````

3.  **Train the model:**
    ```bash
    python3 Train.py
    ```
4. **Amilodogenicity prediction on custom fasta:**
    ```bash
    python3 Predict.py --embeddings ./embeddings/my_embeddings.npy --fasta ./dataset/my_sequences.fasta --output ./output/my_output.csv
    ```
## Citations

If you use this pipeline or the FA-Amy classifier in your research, please cite the original authors:

> Wang, J., Geng, A., Yan, Z., Lin, X., Li, Y., Xu, J., Meng, Y., Zhang, Z., Wei, L., Zou, Q., & Cui, F. (2026). FA-Amy: An amyloid protein prediction model based on protein pre-trained large models and an attention-fusion strategy. International journal of biological macromolecules, 335(Pt 2), 149267. [https://doi.org/10.1016/j.ijbiomac.2025.149267]

🛠 Additionally, this implementation incorporates modifications for:
- Customization for unlabeled inference: Developed a dedicated `Predict.py` based in the author's original `Test.py` module to perform de novo predictions on unknown sequences, decoupling the model from training-specific requirements.
- Compatibility with ESM-C (600M) embeddings.
- Resource optimization for low-VRAM environments.
- Dynamic Path Management: Refactored all scripts to remove hardcoded paths. The pipeline now supports dynamic file handling, making it fully portable across different server environments.
- Metadata Sync: Solved a tensor-to-header mapping issue, ensuring that output csv retain original protein IDs and descriptions from fasta files.

### License notice
The core classifier logic is based on FA-Amy. We have contacted the original authors regarding a formal license. At present, this repository is intended for academic and reproducibility purposes related to Development of a bioinformatics pipeline to identify microbiome proteins in Parkinson's disease.