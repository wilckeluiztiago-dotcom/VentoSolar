"""
Módulo: relatividade.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Ferramentas para cálculos de relatividade especial aplicados a plasmas.
           Focado em fatores de Lorentz, transformações de referencial e rigidez.
Autor: Luiz Tiago Wilcke
Versão: 1.0.0
"""

import numpy as np
from nucleo.constantes import ConstantesFisicas as CF

def fator_lorentz(v_magnitude: np.ndarray) -> np.ndarray:
    """
    Calcula o fator gama de Lorentz: gamma = 1 / sqrt(1 - v^2/c^2).
    Protegido contra v >= c.
    """
    beta_sq = (v_magnitude / CF.C_LUZ)**2
    # Evitar singularidade numérica
    beta_sq = np.minimum(beta_sq, 0.999999999999999) 
    return 1.0 / np.sqrt(1.0 - beta_sq)

def momento_relativistico(m: float, v: np.ndarray) -> np.ndarray:
    """p = gamma * m * v"""
    gamma = fator_lorentz(v)
    return gamma * m * v

def energia_total(m: float, v: np.ndarray) -> np.ndarray:
    """E = gamma * m * c^2"""
    gamma = fator_lorentz(v)
    return gamma * m * CF.C_LUZ_SQ

def transformacao_lorentz_velocidade(v_particula: float, v_referencial: float) -> float:
    """
    Soma relativística de velocidades colineares.
    v' = (v - u) / (1 - uv/c^2)
    """
    numerador = v_particula - v_referencial
    denominador = 1.0 - (v_particula * v_referencial) / CF.C_LUZ_SQ
    return numerador / denominador

def beta_particula(energia_cinetica_ev: float, massa_kg: float) -> float:
    """Retorna beta = v/c dado Ek em eV."""
    Ek_joule = energia_cinetica_ev * CF.QA
    E_rest = massa_kg * CF.C_LUZ_SQ
    gamma = 1.0 + (Ek_joule / E_rest)
    return np.sqrt(1.0 - 1.0/(gamma*gamma))
