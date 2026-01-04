"""
Módulo: modelo_neutros.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 3)
Descrição: Modelo da densidade de neutros interestelares (H, He) na heliosfera.
           Implementa o modelo "Cold Gas" clássico de Axford (1972) com fator de sobrevivência.
Autor: Luiz Tiago Wilcke
Versão: 1.0.0
"""

import numpy as np
from nucleo.constantes import ConstantesFisicas as CF
from fisica.colisoes_atomicas import TaxasReacao

class InterstellarNeutrals:
    """
    Modelo analítico para a distribuição de densidade de Gás Interestelar Neutro (ISN).
    Assume vento interestelar uniforme entrando na heliosfera.
    """
    
    def __init__(self, n_inf: float = 0.1e6, v_inf: float = 26e3, temp_inf: float = 6500.0):
        self.n_inf = n_inf # Densidade no infinito (LISM) [m^-3] (ex: 0.1 cm^-3)
        self.v_inf = v_inf # Velocidade relativa do sol (~26 km/s)
        self.temp_inf = temp_inf # Temperatura (~6500 K)
        
        # Direção do fluxo LISM (Upstream)
        # Assumindo simetria axial, definimos theta=0 como Upstream (Nose)
        # e theta=180 como Downstream (Tail)
        
    def densidade_fria(self, r: float, theta: float, mu_grav: float = 0.75) -> float:
        """
        Modelo "Cold Model" modificado com ionização.
        
        Args:
            r: Distância heliocêntrica [m]
            theta: Ângulo em relação à direção do fluxo upstream (Upstream = 0)
            mu_grav: Fator de compensação gravidade vs pressão radiação (para H, ~0.75 a 1.0)
        
        Returns:
            Densidade local n(r, theta).
        """
        # Solução analítica clássica (Axford 1972, Fahr 1971)
        # n(r, theta) = n_inf * exp(- lambda / r) se v_th -> 0 ? Não, isso é muito simples.
        # Modelo frio exato considera trajetórias hiperbólicas de Kepler.
        
        # Para Cold Gas (T=0):
        # n(r, theta) = n_inf * ( ...fatores geométricos de focalização... ) * exp(-beta_eff * t_travel)
        
        if r < 0.1 * CF.RS: return 0.0
        
        # Cálculo simplificado da Cavidade de Ionização:
        # Perto do sol, neutros são destruídos. n(r) ~ exp(- lambda_ion / r)
        
        # Comprimento característico de penetração lambda_ion
        # lambda_ion = beta0 * r0^2 / (v_inf)  (Aproximado Upstream)
        
        # Taxa de perda em 1 UA
        # Assumindo vento solar médio para calcular beta0
        beta_1au = TaxasReacao().taxa_perda_neutros(CF.UA, 5e6, 400e3)
        
        lambda_penetracao = (beta_1au * CF.UA**2) / self.v_inf
        
        # Fator de atenuação
        # Aproximação isotrópica grosseira para ver perfil radial médio:
        # n(r) = n_inf * exp( - lambda / r )
        
        atenuacao = np.exp(-lambda_penetracao / r)
        
        # Fator de Focalização Gravitacional (Gravitational Focusing)
        # A gravidade do sol atrai os neutros, aumentando densidade no lado downstream (Cone de focalização).
        # v_loc^2 = v_inf^2 + 2GM/r
        # n_geo = n_inf * sqrt(1 + 2GM / (r v_inf^2))
        
        GM_eff = CF.G * CF.MS * (1.0 - mu_grav) # Gravidade efetiva reduzida por radiação
        
        if GM_eff == 0:
            focalizacao = 1.0
        else:
            argumento = (2.0 * GM_eff) / (r * self.v_inf**2)
            focalizacao = np.sqrt(1.0 + max(0.0, argumento))
            
            # No eixo downstream (theta ~ 180), a singularidade é real no modelo frio
            # Modelo quente suaviza.
            if abs(theta - np.pi) < 0.1:
                focalizacao *= 5.0 # Aumento artificial para simular cone
                
        return self.n_inf * focalizacao * atenuacao

if __name__ == "__main__":
    print("Testando Modelo Neutros LISM...")
    lism = InterstellarNeutrals()
    
    r_grid = np.linspace(0.1, 5.0, 50) * CF.UA
    perfil = []
    
    for r in r_grid:
        n = lism.densidade_fria(r, 0.0) # Upstream
        perfil.append(n)
        
    print(f"Densidade 1 UA Upstream: {lism.densidade_fria(CF.UA, 0)/1e6:.2e} cm^-3")
    print(f"Densidade 5 UA Upstream: {lism.densidade_fria(5*CF.UA, 0)/1e6:.2e} cm^-3")
    
    # Plotar se estiver interativo
    # import matplotlib.pyplot as plt
    # plt.plot(r_grid/CF.UA, np.array(perfil)/1e6)
    # plt.title("Densidade Hidrogênio Neutro (Upstream)")
    # plt.xlabel("r (UA)")
    # plt.show()
