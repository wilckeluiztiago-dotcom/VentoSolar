"""
Módulo: turbulencia.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Modelagem de espectros de turbulência MHD e cascata de energia.
           Implementa teorias clássicas (Kolmogorov, Kraichnan) e modelos de dois componentes
           (Slab + 2D) para interação onda-partícula.
Autor: Luiz Tiago Wilcke
Versão: 1.0.0

Referências:
    - Kolmogorov, A. N. (1941). Local structure of turbulence.
    - Kraichnan, R. H. (1965). Inertial-range spectrum of hydromagnetic turbulence.
    - Bieber, J. W., et al. (1994). Proton and electron mean free paths: The Palmer consensus revisited.
"""

import numpy as np
from dataclasses import dataclass
from typing import Callable, Tuple
from nucleo.constantes import ConstantesFisicas as CF

@dataclass
class ParametrosTurbulencia:
    """Configuração dos parâmetros de turbulência do vento solar."""
    comprimento_correlacao: float  # Lambda_c [m] (Outer scale)
    nivel_turbulencia: float       # (delta B / B0)^2
    indice_espectral: float        # 5/3 (Kolmogorov) ou 3/2 (Kraichnan)
    razao_slab_2d: float           # Porcentagem de energia no modo Slab (vs 2D)

class EspectroPotencia:
    """
    Representa o Tensor Espectral de Potência Magnética P_ij(k).
    Fundamental para calcular coeficientes de difusão de partículas.
    """
    
    def __init__(self, params: ParametrosTurbulencia, B0: float):
        self.params = params
        self.B0 = B0
        # Normalização do espectro para que Integral P(k) dk = deltaB^2
        self.delta_B_sq = params.nivel_turbulencia * (B0**2)
        
    def _fator_normalizacao_kolmogorov(self) -> float:
        """
        Calcula C para P(k) = C * k^(-q).
        Int_{k_min}^{inf} C k^(-q) dk = deltaB^2
        k_min = 1 / Lambda_c
        """
        q = self.params.indice_espectral
        lc = self.params.comprimento_correlacao
        k_min = 1.0 / lc
        
        # Integral k^-q = [k^(-q+1) / (-q+1)]
        # Assumindo q > 1.
        # Int = C * (0 - k_min^(-q+1) / (-q+1)) = C * k_min^(1-q) / (q-1)
        # deltaB^2 = C / ((q-1) * k_min^(q-1))
        # C = deltaB^2 * (q-1) * k_min^(q-1)
        
        return self.delta_B_sq * (q - 1.0) * (k_min**(q - 1.0))

    def densidade_energia_slab(self, k: float) -> float:
        """
        Espectro Slab (k paralelo a B0).
        P_slab(k) ~ k^(-q)
        """
        # Geometria Slab: ondas Alfvén propagando ao longo de B0.
        # k é k_parallel.
        
        k_min = 1.0 / self.params.comprimento_correlacao
        
        if k < k_min:
            # Range de injeção de energia (Flat spectrum approximation)
            return self.densidade_energia_slab(k_min)
            
        C = self._fator_normalizacao_kolmogorov()
        # Ajustar pela fração de energia slab
        fr_slab = self.params.razao_slab_2d
        
        return fr_slab * C * (k**(-self.params.indice_espectral))

    def densidade_energia_2d(self, k_perp: float) -> float:
        """
        Espectro 2D (k perpendicular a B0). Estruturas quase-estáticas, flux tubes.
        P_2D(k_perp) ~ k_perp^(-q)
        """
        k_min = 1.0 / self.params.comprimento_correlacao
        
        if k_perp < k_min:
             return self.densidade_energia_2d(k_min)
             
        C = self._fator_normalizacao_kolmogorov() # Simplificando, assumindo mesmo slope
        fr_2d = 1.0 - self.params.razao_slab_2d
        
        return fr_2d * C * (k_perp**(-self.params.indice_espectral))

class CascataEnergia:
    """Modelo fenomenológico da taxa de dissipação de energia turbulenta (heating)."""
    
    @staticmethod
    def taxa_aquecimento_von_karman(rho: float, v_rms: float, L_corr: float) -> float:
        """
        Taxa de decaimento fenomenológica epsilon ~ rho * v^3 / L.
        Aquecimento de prótons via turbulência.
        """
        alpha_von_karman = 0.5 # Constante empírica
        return alpha_von_karman * rho * (v_rms**3) / L_corr

    @staticmethod
    def comprimento_onda_ressonante(rigidez_R: float, B0: float) -> float:
        """
        Calcula o k ressonante para uma partícula.
        k_res ~ 1 / r_Larmor
        r_L = R / (c * B) ?? Não, R = pc/q.
        r_L = p / (qB) = (pc/q) / (cB/c) ?
        
        r_L [m] = R [Volt] / (c * B [Tesla]) ??
        Vamos usar SI: r_L = p / (q B).
        
        Rigidez P = p/q. Então r_L = P / B.
        No código de constantes definimos P [V] = (pc/e).
        Logo p/e = P/c -> p = e P / c.
        r_L = (e P / c) / (e B) = P / (c B). 
        
        Sim, dimensionalmente: [V] / ([m/s][T]) = [J/C] / ([m/s][N/Cm/s]) ... funciona.
        """
        # rigidez R em Volts
        # B0 em Tesla
        # c em m/s
        
        r_L = rigidez_R / (CF.C_LUZ * B0)
        return 1.0 / r_L if r_L > 0 else 0.0

if __name__ == "__main__":
    print("Testando módulo turbulencia.py...")
    
    # Parâmetros típicos a 1 UA
    params = ParametrosTurbulencia(
        comprimento_correlacao=1.0e9, # ~ 0.01 UA
        nivel_turbulencia=0.1,        # (dB/B)^2
        indice_espectral=5.0/3.0,     # Kolmogorov
        razao_slab_2d=0.2             # 20% Slab, 80% 2D (Típico vento solar)
    )
    
    B0_1AU = 5e-9 # 5 nT
    spec = EspectroPotencia(params, B0_1AU)
    
    # Testar espectro em k = 1e-6 m^-1
    k_test = 1e-6
    P_k = spec.densidade_energia_slab(k_test)
    print(f"B0 = {B0_1AU*1e9} nT")
    print(f"P_slab(k={k_test}) = {P_k:.3e} T^2 m")
    
    # Testar ressonância para próton de 10 MeV
    # 10 MeV -> Rigidez?
    # E = 10 MeV. pc ~ sqrt(2 E m c^2) para nao relat, ou relat completo
    from nucleo.constantes import rigidez_magnetica
    
    R_10MeV = rigidez_magnetica(10e6, CF.QA, CF.MP)
    k_res = CascataEnergia.comprimento_onda_ressonante(R_10MeV, B0_1AU)
    lambda_res = 2*np.pi/k_res
    
    print(f"Próton 10 MeV -> Rigidez: {R_10MeV/1e6:.2f} MV")
    print(f"Comprimento de onda ressonante: {lambda_res/1e3:.1f} km")
