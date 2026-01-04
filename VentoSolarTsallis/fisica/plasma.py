"""
Módulo: plasma.py
Descrição: Classes base para definição de propriedades gerais do plasma no vento solar.
Autor: Luiz Tiago Wilcke
"""

import numpy as np

class EspeciePlasma:
    """Classe base para uma espécie de plasma (próton, elétron, alfa)."""
    
    def __init__(self, nome, massa, carga, q_tsallis):
        self.nome = nome
        self.massa = massa
        self.carga = carga
        self.q = q_tsallis
        
    def velocidade_termica(self, temperatura):
        """Calcula a velocidade térmica v_th = sqrt(2*kB*T / m)."""
        from nucleo.constantes import KB
        return np.sqrt(2.0 * KB * temperatura / self.massa)
        
    def frequencia_ciclotron(self, B):
        """Calcula a frequência de cíclotron Omega = |q|B / m."""
        return np.abs(self.carga) * B / self.massa

    def raio_larmor(self, v_perp, B):
        """Calcula o raio de Larmor r_L = v_perp / Omega."""
        omega = self.frequencia_ciclotron(B)
        return v_perp / omega

class PlasmaGlobal:
    """Contém o estado macroscópico do plasma heliosférico."""
    def __init__(self):
        self.especies = []
        
    def adicionar_especie(self, especie):
        self.especies.append(especie)
