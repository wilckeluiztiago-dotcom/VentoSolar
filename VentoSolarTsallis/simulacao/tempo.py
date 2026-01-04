"""
Módulo: tempo.py
Descrição: Gerenciamento do avanço temporal e passos de integração.
Autor: Luiz Tiago Wilcke
"""

import numpy as np

class ControladorTempo:
    def __init__(self, dt_inicial=1.0, tempo_max=3600*24):
        self.dt = dt_inicial
        self.tempo_atual = 0.0
        self.tempo_max = tempo_max
        self.passo = 0
        
    def avancar(self):
        """Avança um passo temporal."""
        self.tempo_atual += self.dt
        self.passo += 1
        return self.tempo_atual
        
    def condicao_CFL(self, v_max, dx_min, cfl_factor=0.5):
        """
        Ajusta dt baseado na condição de Courant-Friedrichs-Lewy.
        dt < C * dx / v
        """
        if v_max > 0:
             self.dt = cfl_factor * dx_min / v_max
        return self.dt
        
    def fim_simulacao(self):
        return self.tempo_atual >= self.tempo_max
