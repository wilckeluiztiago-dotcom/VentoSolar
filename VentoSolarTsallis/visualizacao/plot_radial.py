"""
Módulo: plot_radial.py
Descrição: Gráficos da evolução radial dos parâmetros do vento solar.
Autor: Luiz Tiago Wilcke
"""

import matplotlib.pyplot as plt
import numpy as np

def plotar_perfil_radial(r, dados, label_y, titulo, unidade_y, nome_arquivo=None):
    plt.figure(figsize=(10, 6))
    plt.plot(r, dados, linewidth=2, color='darkblue')
    
    plt.xlabel('Distância Heliocêntrica [R_sol]')
    plt.ylabel(f'{label_y} [{unidade_y}]')
    plt.title(titulo)
    plt.grid(True)
    
    # Identificar 1 UA (~215 Rs)
    plt.axvline(x=215.0, color='red', linestyle='--', label='1 UA (Terra)')
    plt.legend()
    
    if nome_arquivo:
        plt.savefig(nome_arquivo, dpi=300)
        print(f"Gráfico salvo: {nome_arquivo}")
    plt.close()

def plotar_multi_radial(r, dict_dados, titulo, nome_arquivo=None):
    plt.figure(figsize=(12, 8))
    
    for label, dados in dict_dados.items():
        plt.plot(r, dados, label=label, linewidth=2)
        
    plt.xlabel('Distância [R_sol]')
    plt.title(titulo)
    plt.grid(True)
    plt.legend()
    
    if nome_arquivo:
        plt.savefig(nome_arquivo, dpi=300)
    plt.close()
