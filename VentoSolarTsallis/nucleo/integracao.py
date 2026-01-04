"""
Módulo: integracao.py
Descrição: Métodos numéricos para integração (Simpson, Trapézio).
Autor: Luiz Tiago Wilcke
"""

import numpy as np

def integral_trapezio(y, x):
    """
    Calcula a integral definida de y(x) usando a regra do trapézio.
    """
    return np.trapz(y, x)

def integral_simpson(y, x):
    """
    Calcula a integral definida usando a regra de Simpson (precisa de scipy ou implementacao manual).
    Aqui implementamos uma versão simples manual.
    """
    if len(y) % 2 == 0:
        # Simpson requer número ímpar de pontos (número par de intervalos).
        # Ajustamos cortando o último ponto para a regra de Simpson e adicionando trapezio no final.
        y_simp = y[:-1]
        x_simp = x[:-1]
        res = _simpson_core(y_simp, x_simp)
        res += (y[-1] + y[-2]) * (x[-1] - x[-2]) / 2.0
        return res
    else:
        return _simpson_core(y, x)

def _simpson_core(y, x):
    dx = x[1] - x[0] # Assumindo uniforme
    n = len(y) - 1
    soma = y[0] + y[-1]
    
    for i in range(1, n, 2):
        soma += 4 * y[i]
    for i in range(2, n-1, 2):
        soma += 2 * y[i]
        
    return soma * dx / 3.0

def integrar_distribuicao(f_v, v):
    """
    Integra a função de distribuição f(v) sobre o espaço de velocidades 1D.
    """
    return integral_trapezio(f_v, v)
