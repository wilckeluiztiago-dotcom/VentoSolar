"""
Módulo: main_phase2.py
Descrição: Orquestrador da Fase 2 (High Energy Heliospheric Physics).
           Executa simulação de transporte SEP e análises espectrais.
Autor: Luiz Tiago Wilcke
"""

import sys
import os
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(os.getcwd())

from nucleo.constantes import ConstantesFisicas as CF
from componentes.modelo_sep import SimuladorSEP1D
from visualizacao.plot_sep import plotar_espectro_energia

def main():
    print("==========================================================")
    print("   SUPER MODELO VENTO SOLAR TSALLIS - FASE 2 (SEP)")
    print("   Autor: Luiz Tiago Wilcke")
    print("==========================================================")
    
    # 1. Simulação de Evento SEP (Monte Carlo)
    print("\n[1/2] Iniciando Simulação de Transporte Monte Carlo...")
    n_particulas = 50000
    sim = SimuladorSEP1D(n_particulas)
    
    # Injetar espectro Power-law na fonte (E^-2.5) entre 1 e 100 MeV
    energias_injecao = np.random.pareto(a=1.5, size=n_particulas) + 1.0 # Pareto alpha 1.5 -> Power law -2.5
    energias_injecao = energias_injecao[energias_injecao < 100.0] # Cutoff
    energias_injecao *= 1e6 # eV
    # (Amostragem simples para demonstração)
    # Vamos reinicializar com energias variadas
    
    # Re-setup
    count = len(energias_injecao)
    sim.s = np.zeros(count) + 2.0 * CF.RS
    sim.v = np.zeros(count) 
    
    # Converter E -> v
    from nucleo.constantes import energia_cinetica_para_velocidade
    for i in range(count):
        sim.v[i] = energia_cinetica_para_velocidade(energias_injecao[i], CF.MP)
        
    sim.mu = np.random.uniform(0.1, 1.0, count) # Feixe inicial outward
    sim.ativo = np.ones(count, dtype=bool)
    
    # Evoluir
    t_max = 5.0 * 3600 # 5 horas
    dt = 30.0
    steps = int(t_max / dt)
    
    print(f"      Evoluindo {count} partículas por {t_max/3600:.1f} horas...")
    lambda_mfp = 0.3 * CF.UA # Espalhamento moderado
    
    for _ in range(steps):
        sim.passo_temporal_stochastico(dt, None, lambda_mfp)
        
    # 2. Coletar estatísticas em 1 UA
    print("\n[2/2] Analisando espectros em 1 UA...")
    mask_1au = (sim.s > 0.95 * CF.UA) & (sim.s < 1.05 * CF.UA)
    particulas_1au = sim.v[mask_1au]
    
    if len(particulas_1au) > 0:
        # Recuperar energias
        # E = (gamma - 1)mc^2
        # gamma = 1 / sqrt(1 - v^2/c^2)
        betas = particulas_1au / CF.C_LUZ
        gammas = 1.0 / np.sqrt(1.0 - betas**2)
        energies_joule = (gammas - 1.0) * CF.MP * CF.C_LUZ_SQ
        energies_mev = energies_joule / (CF.QA * 1e6)
        
        # Histograma
        bins = np.logspace(0, 2, 20) # 1 a 100 MeV
        hist, edges = np.histogram(energies_mev, bins=bins)
        centros = (edges[:-1] + edges[1:]) / 2.0
        
        fluxo = hist / np.diff(edges) # dN/dE
        
        print(f"      Partículas detectadas: {len(particulas_1au)}")
        
        plotar_espectro_energia(centros, fluxo, nome_arquivo="resultados/espectro_sep_fase2.png")
        print("      Gráfico gerado: resultados/espectro_sep_fase2.png")
    else:
        print("      Nenhuma partícula chegou em 1 UA. Tente aumentar N ou tempo.")

if __name__ == "__main__":
    main()
