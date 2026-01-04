"""
Módulo: espaco.py
Descrição: Definição da grade espacial radial.
Autor: Luiz Tiago Wilcke
"""

import numpy as np
from nucleo.configuracao import Configuracao

class GradeEspacial:
    def __init__(self, config: Configuracao):
        self.r = config.obter_grade_radial()
        self.dr = self.r[1] - self.r[0] # Assumindo uniforme
        self.n_pontos = len(self.r)
        
    def obter_coordenadas(self):
        return self.r
        
    def obter_dx_min(self):
        return self.dr
