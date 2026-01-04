"""
Módulo: espectros.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Análise espectral de energia e fluxos de partículas.
           Gera espectros de lei de potência (Power-laws), identifica quebras espectrais (breaks)
           e ajusta modelos teóricos (Tsallis, Kappa) aos dados simulados.
Autor: Luiz Tiago Wilcke
Versão: 1.0.0
"""

import numpy as np
from scipy.optimize import curve_fit
from nucleo.matematica_avancada import q_logaritmo

def calcular_fluxo_diferencial(energias: np.ndarray, contagens: np.ndarray, 
                               fator_geometrico: float = 1.0) -> np.ndarray:
    """
    Converte contagens brutas de simulação para fluxo diferencial dJ/dE.
    dJ/dE [particulas / (cm^2 s sr MeV)]
    """
    # Largura dos bins de energia
    dE = np.gradient(energias)
    fluxo = contagens / (dE * fator_geometrico)
    return fluxo

def modelo_power_law(E, J0, gamma):
    """J(E) = J0 * E^(-gamma)"""
    return J0 * E**(-gamma)

def modelo_double_power_law(E, J0, gamma1, gamma2, E_break):
    """Lei de potência quebrada (Band function simplificada)."""
    # Apenas para E escalar ou array
    E = np.array(E)
    J = np.zeros_like(E)
    
    mask1 = E < E_break
    mask2 = E >= E_break
    
    val_break = J0 * E_break**(-gamma1)
    
    J[mask1] = J0 * E[mask1]**(-gamma1)
    # Continuidade em E_break: J2 = C2 * E^(-g2) -> C2 * Eb^-g2 = J0 * Eb^-g1
    # C2 = J0 * Eb^(g2-g1)
    
    C2 = J0 * E_break**(gamma2 - gamma1)
    J[mask2] = C2 * E[mask2]**(-gamma2)
    
    return J

def ajustar_espectro_tsallis(velocidades: np.ndarray, f_dist: np.ndarray):
    """
    Tenta ajustar uma q-Gaussiana aos dados de distribuição para extrair T e q.
    Lineariza usando q-logaritmo:
    ln_q(f) = ln_q(A) - B * v^2
    """
    # Isso requer tentar vários q e achar o melhor R^2 no gráfico de dispersão,
    # ou usar curve_fit não linear direto.
    pass # Placeholder para complexidade futura
