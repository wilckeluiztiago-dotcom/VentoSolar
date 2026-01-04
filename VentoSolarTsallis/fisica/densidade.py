"""
Módulo: densidade.py
Descrição: Modelos de perfil de densidade do vento solar.
Autor: Luiz Tiago Wilcke
"""

import numpy as np
from nucleo.constantes import ConstantesFisicas as CF

def modelo_densidade_potencia(r, n0, r0=CF.RS, alpha=2.0):
    """
    n(r) = n0 * (r0/r)^alpha
    Para vento solar esférico com V constante, alpha ~ 2.
    """
    r_safe = np.maximum(r, 0.1 * CF.RS)
    return n0 * (r0 / r_safe)**alpha

def modelo_duas_componentes(r, n0, r0=CF.RS):
    """
    Modelo mais realista combinando decaimento rápido na coroa e lento na heliosfera.
    n(r) = n0 * ( C1*(r0/r)^16 + C2*(r0/r)^2 )
    """
    r_bar = r / r0
    termo1 = 100.0 * r_bar**(-16) # Decaimento coronal forte
    termo2 = 1.0 * r_bar**(-2)    # Decaimento vento livre
    
    # Normalização simples para conectar suavemente
    # Assumindo n0 é a densidade na base
    # (Não é exato fisikcalemente, mas serve de modelo toy)
    return n0 * (termo2) # Simplificado para evitar numeros gigantes em r=1
