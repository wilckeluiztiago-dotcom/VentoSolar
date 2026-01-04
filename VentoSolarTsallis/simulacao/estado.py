"""
Módulo: estado.py
Descrição: Armazena o estado completo de todas as variáveis em um instante t.
Autor: Luiz Tiago Wilcke
"""

import numpy as np

class EstadoSimulacao:
    def __init__(self, grade):
        self.n_pontos = grade.n_pontos
        
        # Variáveis Hidrodinâmicas primárias (arrays numpy)
        self.velocidade_proton = np.zeros(self.n_pontos)
        self.densidade_proton = np.zeros(self.n_pontos)
        self.temperatura_proton = np.zeros(self.n_pontos)
        
        # Variáveis derivadas
        self.campo_magnetico = np.zeros(self.n_pontos)
        self.pressao_termica = np.zeros(self.n_pontos)
        
    def salvar_snapshot(self):
        """Retorna uma cópia profunda dos dados para histórico."""
        import copy
        return copy.deepcopy(self.__dict__)
