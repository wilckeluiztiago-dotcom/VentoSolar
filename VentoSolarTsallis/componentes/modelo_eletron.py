"""
Módulo: modelo_eletron.py
Descrição: Especialização para o componente de elétrons (core + halo).
Autor: Luiz Tiago Wilcke
"""

from fisica.plasma import EspeciePlasma
from nucleo.constantes import ME, QA
from nucleo.tsallis_dist import distribuicao_tsallis

class ModeloEletron(EspeciePlasma):
    def __init__(self, q_param=2.5):
        # Elétrons com carga negativa
        super().__init__("Eletron", ME, -QA, q_param)
        
    def fluxo_calor(self, grad_T):
        """Leis de fluxo de calor q-modificadas."""
        # q = -K * nabla T
        # K depende de q
        # Simplificação
        return 0.0

    def distribuicao_dual(self, v, v_th_core, v_th_halo, razao_densidade):
        """
        Modelo soma de duas Maxwellianas (ou Tsallis).
        Core (frio) + Halo (quente/supratérmico)
        """
        # Core geralmente Maxwelliano (q=1)
        f_core = distribuicao_tsallis(v, v_th_core, 1.0)
        
        # Halo geralmente Kappa/Tsallis (q > 1)
        f_halo = distribuicao_tsallis(v, v_th_halo, self.q)
        
        # Combinação ponderada
        return (1.0 - razao_densidade)*f_core + razao_densidade*f_halo
