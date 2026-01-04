"""
Módulo: q_algebra.py
Descrição: Biblioteca de funções da álgebra-q (logaritmo-q e exponencial-q).
Autor: Luiz Tiago Wilcke
"""

import numpy as np

def q_log(x, q):
    """
    Calcula o q-logaritmo de x.
    ln_q(x) = (x^(1-q) - 1) / (1-q)
    
    Args:
        x (float ou array): Valor de entrada (deve ser > 0).
        q (float): Parâmetro entrópico.
    """
    if q == 1.0:
        return np.log(x)
    else:
        return (x**(1.0 - q) - 1.0) / (1.0 - q)

def q_exp(x, q):
    """
    Calcula a q-exponencial de x.
    exp_q(x) = [1 + (1-q)x]^(1/(1-q)) se base > 0, senão 0.
    
    Args:
        x (float ou array): Valor de entrada.
        q (float): Parâmetro entrópico.
    """
    if q == 1.0:
        return np.exp(x)
    
    base = 1.0 + (1.0 - q) * x
    
    # Tratamento para arrays numpy
    if isinstance(base, np.ndarray):
        resultado = np.zeros_like(base)
        mask = base > 0
        resultado[mask] = base[mask] ** (1.0 / (1.0 - q))
        return resultado
    else:
        if base > 0:
            return base ** (1.0 / (1.0 - q))
        else:
            return 0.0

def q_soma(x, y, q):
    """
    Soma deformada de Tsallis.
    x (+)_q y = x + y + (1-q)xy
    """
    return x + y + (1.0 - q) * x * y

def q_produto(x, y, q):
    """
    Produto deformado de Tsallis.
    x (*)_q y = [x^(1-q) + y^(1-q) - 1]^(1/(1-q))
    """
    if q == 1.0:
        return x * y
    
    val = x**(1.0-q) + y**(1.0-q) - 1.0
    if isinstance(val, np.ndarray):
        res = np.zeros_like(val)
        mask = val > 0
        res[mask] = val[mask]**(1.0/(1.0-q))
        return res
    else:
        return val**(1.0/(1.0-q)) if val > 0 else 0.0
