"""
Módulo: entropia.py
Descrição: Cálculo da Entropia de Tsallis.
Autor: Luiz Tiago Wilcke
"""

import numpy as np

def entropia_tsallis(f_v, v, q):
    """
    S_q = (1 - Integral(f(v)^q dv)) / (q - 1)
    (Nota: A definição exata depende da normalização de probabilidade)
    Aqui assumimos que f_v é densidade de probabilidade normalizada.
    
    Args:
        f_v: Valores da função de distribuição
        v: Grid de velocidades
        q: Parâmetro de Tsallis
    """
    if q == 1.0:
        # Entropia de Shannon-Boltzmann: -Integral(f ln f)
        integrando = -f_v * np.log(f_v + 1e-30) # +epsilon para log(0)
        return np.trapz(integrando, v)
    else:
        # Entropia Tsallis
        integral_fq = np.trapz(f_v**q, v)
        return (1.0 - integral_fq) / (q - 1.0)
