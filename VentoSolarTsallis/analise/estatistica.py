"""
Módulo: estatistica.py
Descrição: Cálculo de momentos estatísticos das distribuições de plasma.
Autor: Luiz Tiago Wilcke
"""

import numpy as np

def calcular_momento(f_v, v, ordem):
    """
    M_n = Integral(v^n * f(v) dv)
    """
    integrando = (v**ordem) * f_v
    # Integração simples (trapezoidal)
    return np.trapz(integrando, v)

def temperatura_efetiva(f_v, v, massa):
    """
    T_eff = (m / kB) * Variance_v
    """
    from nucleo.constantes import KB
    
    n = calcular_momento(f_v, v, 0)
    if n == 0: return 0.0
    
    # Velocidade média
    v_media = calcular_momento(f_v, v, 1) / n
    
    # Segundo momento centrado
    v2_medio = calcular_momento(f_v, v, 2) / n
    variancia = v2_medio - v_media**2
    
    return (massa * variancia) / KB
