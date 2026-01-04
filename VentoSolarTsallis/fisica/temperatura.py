"""
Módulo: temperatura.py
Descrição: Modelos de perfil de temperatura (polytropic/adiabatic) não-extensiva.
Autor: Luiz Tiago Wilcke
"""

import numpy as np
from nucleo.constantes import ConstantesFisicas as CF

def perfil_temperatura_polytropico(r, T0, r0=CF.RS, gamma=1.5):
    """
    T(r) = T0 * (r/r0)^(2(1-gamma))
    Para adiabático gama=5/3 (monoatômico) -> r^(-4/3)
    Para politrópico observado vento solar: r^(-0.5) a r^(-0.7)
    """
    r_safe = np.maximum(r, 0.1 * CF.RS)
    expoente = 2.0 * (1.0 - gamma)
    # Mas comumente escrito como T ~ r^(-beta)
    # Vamos usar beta como parâmetro direto
    beta = 0.7 
    return T0 * (r_safe / r0)**(-beta)

def aquecimento_friccional(r):
    """
    Termo fonte de aquecimento (simulado).
    """
    return 0.0
