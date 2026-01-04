"""
Módulo: velocidade.py
Descrição: Perfil de velocidade macroscópica do vento solar (Aceleração).
Autor: Luiz Tiago Wilcke
"""

import numpy as np
from nucleo.constantes import ConstantesFisicas as CF

def perfil_velocidade_parker(r, v_final, v_base=10e3, r_critico=5*CF.RS):
    """
    Perfil fenomenológico de aceleração do vento solar.
    V(r)^2 = V0^2 + Vinf^2 * (1 - exp(-(r-r0)/Rc))
    """
    
    # Modelo sigmoid simples para V(r)
    # V(r) = V_base + (V_final - V_base) * (1 - exp(-(r - RS)/r_critico))
    
    argumento = -(r - CF.RS) / r_critico
    fator = 1.0 - np.exp(argumento)
    
    return v_base + (v_final - v_base) * fator

def velocidade_som_plasma(T_e, T_p):
    """
    Calcula velocidade do som iônico Cs.
    """
    from nucleo.constantes import KB, MP
    # Cs = sqrt(kB * (Te + 3Tp) / mp) - aprox
    return np.sqrt(KB * (T_e + 3.0 * T_p) / MP)
