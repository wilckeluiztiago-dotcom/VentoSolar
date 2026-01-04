"""
Módulo: interacoes_onda_particula.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Cálculo de taxas de interação onda-partícula usando Teoria Quasilinear (QLT).
           Determina os caminhos livres médios (Mean Free Paths) baseados no espectro de turbulência.
Autor: Luiz Tiago Wilcke
Versão: 1.0.0
"""

import numpy as np
from nucleo.constantes import ConstantesFisicas as CF
from fisica.turbulencia import EspectroPotencia, CascataEnergia

class QLTTheory:
    """
    Implementação da Teoria Quasilinear para espalhamento de partículas.
    Ref: Jokerst (1966), Schlickeiser (1989).
    """
    
    def __init__(self, espectro: EspectroPotencia):
        self.espectro = espectro
        
    def taxa_espalhamento_pitch(self, mu: float, v: float, rigidez: float, B0: float) -> float:
        """
        Calcula phi(mu) = D_mumu / (1-mu^2).
        Depende da ressonância ciclotrônica k = Omega / (v * mu).
        """
        if abs(mu) < 1e-4: return 0.0 # Evitar singularidade no gap 90 graus (slab)
        
        # Número de onda ressonante (Gyroresonance condition)
        # w - k_par * v_par = n * Omega
        # Assumindo magnetostática (w=0) e n=1 (fundamental):
        # |k_res| = Omega / |v_par| = Omega / (v * |mu|)
        
        # Omega relativístico = Omega_0 / gamma
        # Rigidez P = p c / q => p = q P / c.  gamma = E/mc^2
        # É mais prático usar escalas de comprimento. k_res = 1 / (r_L * mu)
        
        r_L = rigidez / (CF.C_LUZ * B0)
        if r_L == 0: return 0.0
        
        k_res = 1.0 / (r_L * abs(mu))
        
        # Potência do espectro em k_res
        P_k = self.espectro.densidade_energia_slab(k_res)
        
        # Taxa de espalhamento nu ~ Omega * (k P(k) / B0^2)
        # Aproximação proporcional
        omega = CF.QA * B0 / (self.espectro.params.massa if hasattr(self.espectro.params, 'massa') else CF.MP)
        
        # D_mumu ~ pi/2 * Omega * (k_res * P_slab(k_res) / B0^2) * (1-mu^2)
        termo_turbulencia = (k_res * P_k) / (B0**2)
        
        D_mumu = (np.pi / 2.0) * omega * termo_turbulencia * (1.0 - mu**2)
        
        return D_mumu

    def caminho_livre_medio(self, rigidez_R: float, B0: float) -> float:
        """
        Calcula lambda_parallel usando a aproximação QLT Slab.
        lambda_par = (3 v / 8) * Integral(-1, 1) [ (1-mu^2)^2 / D_mumu ] dmu
        
        Resultado analítico para espectro Kolmogorov (q=5/3) puro slab:
        lambda / r_L ~ Const * (B0 / dB)^2 * (L_corr / r_L)^(q-1) ??
        """
        # Usando a "Consensus" approximation (Palmer 1982, Bieber 1994)
        # Rl = lambda_par. 
        
        # Recuperar parâmetros
        q_index = self.espectro.params.indice_espectral
        lc = self.espectro.params.comprimento_correlacao
        turbulence_level = self.espectro.params.nivel_turbulencia # (dB/B0)^2
        
        # Raio de Larmor r_L em metros
        # r_L = R[V] / (c B)
        r_L = rigidez_R / (CF.C_LUZ * B0)
        
        if r_L == 0: return 0.0
        
        # Fórmula aproximada Zank et al. (1998):
        # lambda ~ C(q) * r_L^(2-q) * lc^(q-1) / (dB/B0)^2
        # Para Kolmogorov (5/3): lambda ~ r_L^(1/3) * lc^(2/3)
        
        # Constante aproximada
        C_q = 1.0 # Ordem de unidade
        
        # lambda / r_L = ...
        # (dB/B)^2 é turbulence_level
        
        if lc <= 0 or turbulence_level <= 0: return 1.0 * CF.UA
        
        term = (r_L / lc)**(2.0 - q_index)
        lambda_par = C_q * (lc / turbulence_level) * term
        
        return lambda_par
        
if __name__ == "__main__":
    print("Testando interacoes QLT...")
    # placeholder test
