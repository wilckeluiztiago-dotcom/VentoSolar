"""
Módulo: limitadores.py
Descrição: Condições de contorno e limitadores de fluxo para estabilidade numérica.
Autor: Luiz Tiago Wilcke
"""

import numpy as np

def aplicar_contorno_interno(valores, valor_base):
    """
    Fixa o valor na superfície solar (r = R_sun).
    """
    valores[0] = valor_base
    return valores

def aplicar_contorno_externo_outflow(valores):
    """
    Condição de saída livre (Neumann zero ou extrapolação linear).
    """
    valores[-1] = 2.0 * valores[-2] - valores[-3]
    return valores

def minmod(a, b):
    """Limitador MinMod para inclinações."""
    if a * b > 0:
        return np.sign(a) * min(abs(a), abs(b))
    else:
        return 0.0
