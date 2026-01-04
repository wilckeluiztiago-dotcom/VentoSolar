"""
Módulo: plot_distribuicao.py
Descrição: Plotagem das funções de distribuição de velocidade (VDFs).
Autor: Luiz Tiago Wilcke
"""

import matplotlib.pyplot as plt
import numpy as np

def plotar_vdf(v, f_v, titulo="Função de Distribuição de Velocidade", nome_arquivo=None):
    plt.figure(figsize=(10, 6))
    plt.plot(v / 1000.0, f_v, label="VDF Global", linewidth=2) # km/s
    plt.yscale('log')
    plt.xlabel('Velocidade [km/s]')
    plt.ylabel('f(v) [s/m]')
    plt.title(titulo)
    plt.grid(True, which="both", ls="-", alpha=0.5)
    plt.legend()
    
    if nome_arquivo:
        plt.savefig(nome_arquivo, dpi=300)
        print(f"Gráfico salvo: {nome_arquivo}")
    else:
        plt.show()
    plt.close()

def comparar_vdfs(v, lista_f_v, labels, titulo="Comparação de VDFs", nome_arquivo=None):
    plt.figure(figsize=(10, 6))
    colors = ['blue', 'red', 'green', 'orange']
    
    for i, f in enumerate(lista_f_v):
        cor = colors[i % len(colors)]
        plt.plot(v / 1000.0, f, label=labels[i], color=cor, linewidth=2)
        
    plt.yscale('log')
    plt.xlabel('Velocidade [km/s]')
    plt.ylabel('f(v)')
    plt.title(titulo)
    plt.grid(True, which="both")
    plt.legend()
    
    if nome_arquivo:
        plt.savefig(nome_arquivo, dpi=300)
    plt.close()
