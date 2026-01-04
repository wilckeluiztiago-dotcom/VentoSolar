"""
Módulo: interacoes.py
Descrição: Interações entre espécies (colisões, troca de energia).
Autor: Luiz Tiago Wilcke
"""

import numpy as np

def frequencia_colisao(n, T, especie1, especie2):
    """
    Frequência de colisão Coulombiana simplificada ~ n / T^1.5
    """
    # Constante de proporcionalidade genérica para plasma astrofísico
    return 1.0e-6 * n * (T**(-1.5))

def troca_energia_q(T1, T2, q):
    """
    Taxa de relaxação de temperatura modificada para estatística não-extensiva.
    """
    # A relaxação pode ser mais lenta ou rápida dependendo de q
    # Hipótese: relaxação ~ (T2 - T1) * fator_q
    fator_q = 1.0 / q
    return (T2 - T1) * fator_q
