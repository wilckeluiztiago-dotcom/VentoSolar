"""
Módulo: derivadas.py
Descrição: Métodos numéricos para cálculo de derivadas espaciais e temporais.
Autor: Luiz Tiago Wilcke
"""

import numpy as np

def derivada_central_1d(y, x):
    """
    Calcula a derivada primeira dy/dx usando diferenças finitas centrais.
    """
    dydx = np.zeros_like(y)
    
    # Pontos internos (O(h^2))
    dydx[1:-1] = (y[2:] - y[:-2]) / (x[2:] - x[:-2])
    
    # Bordas (diferença avançada/atrasada)
    dydx[0] = (y[1] - y[0]) / (x[1] - x[0])
    dydx[-1] = (y[-1] - y[-2]) / (x[-1] - x[-2])
    
    return dydx

def derivada_segunda_1d(y, x):
    """
    Calcula a derivada segunda d2y/dx2.
    """
    d2ydx2 = np.zeros_like(y)
    dx = x[1] - x[0] # Assumindo grade uniforme para simplificar
    
    # Centrada: (f(x+h) - 2f(x) + f(x-h)) / h^2
    d2ydx2[1:-1] = (y[2:] - 2*y[1:-1] + y[:-2]) / (dx**2)
    
    # Bordas (repetir vizinho)
    d2ydx2[0] = d2ydx2[1]
    d2ydx2[-1] = d2ydx2[-2]
    
    return d2ydx2

def gradiente_esferico(f, r):
    """
    Calcula o gradiente radial em coordenadas esféricas: df/dr
    """
    return derivada_central_1d(f, r)

def divergente_esferico_radial(f_r, r):
    """
    Calcula o divergente de um campo vetorial radial A = f_r(r) r_unit.
    div A = (1/r^2) * d(r^2 * f_r)/dr
    """
    termo = (r**2) * f_r
    derivada = derivada_central_1d(termo, r)
    
    div = np.zeros_like(derivada)
    mask = r > 0
    div[mask] = (1.0 / r[mask]**2) * derivada[mask]
    
    return div
