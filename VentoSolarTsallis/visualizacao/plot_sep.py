"""
Script auxiliar para plotar resultados de SEP (Phase 2).
"""

import matplotlib.pyplot as plt
import numpy as np

def plotar_espectro_energia(energias, fluxo, titulo="Espectro de Energia SEP", nome_arquivo="espectro_sep.png"):
    plt.figure(figsize=(10, 8))
    plt.loglog(energias, fluxo, 'o-', linewidth=2, markersize=4, label='Simulação (Monte Carlo)')
    
    plt.xlabel('Energia [MeV]')
    plt.ylabel('Fluxo Diferencial [part / (cm² s sr MeV)]')
    plt.title(titulo)
    plt.grid(True, which="both", linestyle='--', alpha=0.5)
    plt.legend()
    
    plt.savefig(nome_arquivo, dpi=300)
    plt.close()
