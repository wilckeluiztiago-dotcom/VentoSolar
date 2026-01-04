"""
Módulo: modelo_alfa.py
Descrição: Especialização para partículas alfa (Hélio duplamente ionizado).
Autor: Luiz Tiago Wilcke
"""

from fisica.plasma import EspeciePlasma
from nucleo.constantes import MP, QA

class ModeloAlfa(EspeciePlasma):
    def __init__(self, q_param=1.2):
        # Massa ~ 4mp, Carga = 2e
        super().__init__("Alfa", 4.0*MP, 2.0*QA, q_param)
        
    def deriva_diferencial(self, v_alpha, v_proton):
        """
        V_alpha - V_proton. Frequentemente da ordem da velocidade de Alfven local.
        """
        return v_alpha - v_proton
