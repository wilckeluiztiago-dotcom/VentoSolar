"""
Módulo: pickup_ions.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 3)
Descrição: Modelo da população de íons Pickup (PUIs) gerados na heliosfera.
           PUIs nascem com V ~ 0 no referencial do neutro, e são varridos pelo campo magnético
           ganhando uma distribuição em anel (Ring Distribution) ou concha (Shell) no marco do vento solar.
Autor: Luiz Tiago Wilcke
"""

import numpy as np
from nucleo.constantes import ConstantesFisicas as CF
from componentes.modelo_neutros import InterstellarNeutrals
from fisica.colisoes_atomicas import TaxasReacao

class PickupIonModel:
    """
    Gerencia a criação e evolução da densidade de PUIs.
    """
    
    def __init__(self, neutrals: InterstellarNeutrals):
        self.neutrals = neutrals
        
    def taxa_producao_local(self, r: float, theta: float, n_sw: float, v_sw: float) -> float:
        """
        S_pui(r, theta) = n_neutro(r, theta) * beta_loss(r)
        """
        n_n = self.neutrals.densidade_fria(r, theta)
        
        # Beta loss (ionização total)
        # Assumindo simetria esférica para a fonte de ionização (Sol)
        beta_tot = TaxasReacao.taxa_perda_neutros(r, n_sw, v_sw)
        
        return n_n * beta_tot

    def densidade_pui_steady_state(self, r: float, theta: float, n_sw_1au: float, v_sw: float) -> float:
        """
        Densidade acumulada de PUIs assumindo fluxo constante.
        n_pui(r) = (1 / r^2 v_sw) * Integral_rmin^r (S_pui(r') * r'^2) dr'
        
        Equação de continuidade esférica estacionária:
        (1/r^2) d(r^2 n V)/dr = S
        """
        # Integração numérica simples da fonte ao longo da linha de fluxo radial
        # dr' até r atual
        
        # Grid de integração de r_min=0.1 AU até r
        n_steps = 100
        r_min = 0.1 * CF.UA
        if r <= r_min: return 0.0
        
        rs = np.linspace(r_min, r, n_steps)
        dr = rs[1] - rs[0]
        
        integral = 0.0
        
        # Assumindo n_sw(r') varia com 1/r^2 para calcular a taxa de perda beta
        # n_sw(r') = n_sw_1au * (1au / r')^2
        
        for ri in rs:
            n_sw_local = n_sw_1au * (CF.UA / ri)**2
            S = self.taxa_producao_local(ri, theta, n_sw_local, v_sw)
            integral += S * ri**2 * dr
            
        n_pui = integral / (r**2 * v_sw)
        return n_pui

    def distribuicao_velocidade_pui(self, v_mag: float, v_sw: float) -> float:
        """
        Função de distribuição f(v) isotropicada (Shell distribution).
        No frame do vento solar, PUIs formam uma casca esférica com v = v_sw.
        
        Com espalhamento adiabático (Vasyliunas & Siscoe 1976):
        f(w) ~ w^-1.5 para w < v_sw   (Resfriamento adiabático preenche o interior da casca)
        f(w) = cutoff em w = v_sw
        
        Onde w é velocidade no frame do vento.
        Args:
            v_mag: Velocidade no referencial do vento solar (w).
        """
        if v_mag > v_sw:
            return 0.0 # Cutoff abrupto (sem difusão de energia)
        
        # Espectro canônico de Vasyliunas & Siscoe
        # f(w) ~ w^(-3/2)
        # Evitar singularidade em w=0
        w_safe = max(v_mag, 0.01 * v_sw)
        
        return w_safe**(-1.5)

if __name__ == "__main__":
    print("Testando Modelo Pickup Ions...")
    
    isn = InterstellarNeutrals()
    pui = PickupIonModel(isn)
    
    # Densidade PUI em 1 UA e 5 UA
    # Nsw 1au = 5e6
    vsw = 400e3
    
    # PUI H+
    n_pui_1 = pui.densidade_pui_steady_state(CF.UA, 0, 5e6, vsw)
    n_pui_5 = pui.densidade_pui_steady_state(5*CF.UA, 0, 5e6, vsw)
    
    print(f"Densidade PUI (1 UA): {n_pui_1/1e6:.4f} cm^-3")
    print(f"Densidade PUI (5 UA): {n_pui_5/1e6:.4f} cm^-3")
    print(f"Razão PUI/SW (1 UA): {n_pui_1/5e6:.4f}")
    
    # Em 5 UA, n_sw cai para 5e6/25 = 0.2 cm^-3
    # n_pui deve crescer relativamente ou estabilizar?
    n_sw_5 = 5e6 * (1.0/5.0)**2
    print(f"Razão PUI/SW (5 UA): {n_pui_5/n_sw_5:.4f}")
    
    # Em distâncias grandes (outer heliosphere), PUI domina pressão.
