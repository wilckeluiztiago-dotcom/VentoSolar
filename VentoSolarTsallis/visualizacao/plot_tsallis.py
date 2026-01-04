"""
Módulo: plot_tsallis.py
Descrição: Visualização específica das propriedades do parâmetro q de Tsallis.
Autor: Luiz Tiago Wilcke
"""

import matplotlib.pyplot as plt
import numpy as np

def plotar_efeito_q(v, lista_q, v_th, nome_arquivo=None):
    """
    Plota como a distribuição muda para diferentes valores de q.
    """
    from nucleo.tsallis_dist import distribuicao_tsallis
    
    plt.figure(figsize=(10, 6))
    
    for q in lista_q:
        f = distribuicao_tsallis(v, v_th, q)
        # Normalizar pelo máximo para comparar formas
        f_norm = f / np.max(f)
        plt.plot(v/v_th, f_norm, label=f'q = {q}', linewidth=2)
        
    plt.yscale('log')
    plt.ylim(1e-4, 1.5)
    plt.xlabel('v / v_th')
    plt.ylabel('f(v) normalizada')
    plt.title('Efeito do Parâmetro q (Supratermicidade)')
    plt.grid(True, which="both")
    plt.legend()
    
    if nome_arquivo:
        plt.savefig(nome_arquivo, dpi=300)
    plt.close()
