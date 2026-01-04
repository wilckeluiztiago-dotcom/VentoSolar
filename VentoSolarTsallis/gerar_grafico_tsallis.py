"""
Script: gerar_grafico_tsallis.py
Descrição: Gera um gráfico detalhado da Dsitribuição de Tsallis para diferentes valores de q.
Autor: Luiz Tiago Wilcke
"""

import sys
import os
import numpy as np
import matplotlib.pyplot as plt

# Adicionar diretório atual ao path para importar módulos do projeto
sys.path.append(os.getcwd())

from nucleo.tsallis_dist import distribuicao_tsallis
from nucleo.constantes import KB, MP

def main():
    print("Gerando gráfico detalhado da Distribuição de Tsallis...")
    
    # Configuração
    v_th = 400e3 # 400 km/s (velocidade térmica típica)
    v = np.linspace(-2000e3, 2000e3, 2000) # Grid de velocidade
    
    # Valores de q para comparar
    valores_q = [1.0, 1.2, 1.5, 2.0, 2.5]
    cores = ['black', 'blue', 'green', 'orange', 'red']
    labels = [f'q = {q:.1f} (Maxwell)' if q==1 else f'q = {q:.1f}' for q in valores_q]
    
    plt.figure(figsize=(12, 8))
    
    for q, cor, label in zip(valores_q, cores, labels):
        f = distribuicao_tsallis(v, v_th, q)
        # Normalização pelo pico para facilitar comparação visual da forma
        f_norm = f / np.max(f)
        plt.plot(v/1e3, f_norm, label=label, color=cor, linewidth=2.5)
        
    plt.yscale('log')
    plt.ylim(1e-5, 1.5)
    plt.xlim(-2000, 2000)
    
    plt.title('Função de Distribuição de Tsallis (q-Gaussiana)', fontsize=16)
    plt.xlabel('Velocidade [km/s]', fontsize=14)
    plt.ylabel('Probabilidade (Normalizada pelo Pico) [log]', fontsize=14)
    plt.grid(True, which="both", linestyle='--', alpha=0.7)
    plt.legend(fontsize=12)
    
    output_file = "grafico_tsallis_detalhado.png"
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f"Gráfico salvo com sucesso: {output_file}")

if __name__ == "__main__":
    main()
