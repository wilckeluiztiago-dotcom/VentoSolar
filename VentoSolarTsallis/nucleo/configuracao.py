"""
Módulo: configuracao.py
Descrição: Define os parâmetros de configuração da simulação e do modelo de Tsallis.
Autor: Luiz Tiago Wilcke
"""

import numpy as np

class Configuracao:
    def __init__(self):
        # Parâmetros Espaciais
        self.raio_inicial = 1.01 # Em Raios Solares (RS)
        self.raio_final = 215.0  # Em Raios Solares (aprox 1 UA)
        self.num_pontos_grade = 1000
        
        # Parâmetros de Tsallis (q-Gaussianos)
        # q < 1: Supressão de caudas (compacto)
        # q = 1: Maxwell-Boltzmann (Gaussiana)
        # q > 1: Caudas longas (Power-law)
        self.q_proton = 1.5      # Parâmetro q para prótons
        self.q_eletron = 2.5     # Parâmetro q para elétrons (supratérmicos)
        self.q_alfa = 1.2        # Parâmetro q para partículas alfa
        
        # Condições de Contorno na Coroa Solar (Base)
        self.densidade_base = 1.0e14 # m^-3 (n0)
        self.temp_base_proton = 1.5e6 # K
        self.temp_base_eletron = 1.2e6 # K
        self.velocidade_base = 10.0e3 # m/s (subsônica)

    def obter_grade_radial(self):
        """Retorna os pontos da grade radial em unidades de Raios Solares."""
        return np.linspace(self.raio_inicial, self.raio_final, self.num_pontos_grade)

    def info(self):
        """Retorna um dicionário com informações da configuração."""
        return {
            "R_inicial": f"{self.raio_inicial} RS",
            "R_final": f"{self.raio_final} RS",
            "N_pontos": self.num_pontos_grade,
            "q_proton": self.q_proton,
            "q_eletron": self.q_eletron
        }
