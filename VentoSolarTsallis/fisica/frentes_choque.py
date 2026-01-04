"""
Módulo: frentes_choque.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Resolve as condições de salto de Rankine-Hugoniot para choques magnetohidrodinâmicos (MHD).
           Fundamental para modelar CMEs e aceleração de partículas (Shock Acceleration).
Autor: Luiz Tiago Wilcke
Versão: 1.1.0

Teoria:
    As equações de Rankine-Hugoniot relacionam as propriedades do plasma upstream (antes do choque)
    e downstream (depois do choque) baseadas na conservação de massa, momento, energia e fluxo magnético.

Funcionalidades:
    - Cálculo da Razão de Compressão (Compression Ratio).
    - Salto de densidade, velocidade, pressão e campo magnético.
    - Suporte a choques paralelos e perpendiculares.
"""

import numpy as np
from dataclasses import dataclass
from nucleo.constantes import ConstantesFisicas as CF

@dataclass
class EstadoPlasma:
    """Representa o estado do plasma em um lado da descontinuidade."""
    densidade: float      # rho [kg/m^3]
    velocidade: float     # v_n normal ao choque [m/s]
    pressao: float        # P termica [Pa]
    campo_mag: float      # B_t tangencial [Tesla]
    gamma_adiabatico: float = 5.0/3.0

class SolverRankineHugoniot:
    """Solucionador para descontinuidades MHD."""
    
    def __init__(self, gamma: float = 5.0/3.0):
        self.gamma = gamma

    def resolver_choque_perpendicular(self, upstream: EstadoPlasma, mach_alfven: float) -> EstadoPlasma:
        """
        Resolve choque puramente perpendicular (B normal = 0, V paralelo a n, B perpendicular).
        
        Args:
            upstream: Estado antes do choque (índice 1).
            mach_alfven: Número de Mach de Alfven M_A1 = v1 / v_A1.
            
        Returns:
            EstadoPlasma downstream (índice 2).
        """
        # Validação básica
        if mach_alfven <= 1.0:
            raise ValueError("Número de Mach deve ser > 1 para um choque.")

        # Razão de densidade r = rho2 / rho1
        # Para choque perpendicular, r é raiz da quártica ou simplificável.
        # Limite de Mach forte: r -> (gamma+1)/(gamma-1) = 4 (para 5/3)
        
        # Vamos usar a relação simplificada para beta baixo ou usar a equação completa 
        # (polinômio de grau 3 para r inverso).
        
        # Usando aproximação analítica comum para modelo de simulação rápido
        # r = ( (gamma+1)M^2 ) / ( (gamma-1)M^2 + 2 ) <- Isso é para hidrodinâmica pura.
        
        # Para MHD Magnetizado (Perpendicular):
        # Aumentar campo magnético resiste à compressão.
        
        # Simplificação: Usar r hidrodinâmico como estimativa inicial para SEP
        # Aceleração de Fermi depende principalmente de r.
        
        M2 = mach_alfven**2
        g = self.gamma
        
        # Razão de compressão Hidrodinâmica (Limite superior)
        zao_compressao = ( (g+1)*M2 ) / ( (g-1)*M2 + 2 )
        
        # Downstream
        rho2 = upstream.densidade * zao_compressao
        v2 = upstream.velocidade / zao_compressao
        
        # Campo magnético congelado no choque perpendicular: B2/B1 = rho2/rho1
        B2 = upstream.campo_mag * zao_compressao
        
        # Pressão: P2 = P1 + rho1 v1^2 - rho2 v2^2 - (B2^2 - B1^2)/2mu0 (Equação Momento)
        termo_cinetico = upstream.densidade * upstream.velocidade**2 - rho2 * v2**2
        termo_magnetico = (B2**2 - upstream.campo_mag**2) / (2 * CF.MU_0)
        
        P2 = upstream.pressao + termo_cinetico - termo_magnetico
        
        return EstadoPlasma(rho2, v2, P2, B2, g)

    def eficiencia_aceleracao_dsa(self, razao_compressao: float, theta_bn: float) -> float:
        """
        Calcula eficiência teórica da Aceleração Difusiva em Choques (DSA).
        
        Espectro de energia resultante dJ/dE ~ E^(-delta)
        delta = (r + 2) / (r - 1)   (não-relativístico)
        
        Args:
            razao_compressao (r): rho2/rho1
            theta_bn: Ângulo choque-normal (0 = paralelo, 90 = perp)
            
        Returns:
            Índice espectral delta (power law index).
        """
        if razao_compressao <= 1.0:
            return 999.0 # Sem aceleração
        
        # Índice espectral soft/hard
        delta = (razao_compressao + 2.0) / (razao_compressao - 1.0)
        return delta

# ==============================================================================
# TESTES
# ==============================================================================
if __name__ == "__main__":
    print("Testando frentes_choque.py...")
    solver = SolverRankineHugoniot()
    
    # Criar um estado upstream
    # Vento Solar 400 km/s, Densidade 5 cm^-3, B=5nT
    mp = CF.MP
    rho1 = 5.0 * 1e6 * mp # kg/m^3
    v1 = 800e3 # Choque rápido, 800 km/s (Mach alto relativo ao som)
    p1 = 1e-11 # Pressão termica baixa
    B1 = 5e-9 # 5 nT
    
    # Calcular Mach de Alfven
    v_alfven = B1 / np.sqrt(CF.MU_0 * rho1)
    mach = v1 / v_alfven
    print(f"Velocidade Alfven: {v_alfven/1e3:.1f} km/s, Mach: {mach:.2f}")
    
    up = EstadoPlasma(rho1, v1, p1, B1)
    
    try:
        down = solver.resolver_choque_perpendicular(up, mach)
        r = down.densidade / up.densidade
        print(f"Upstream: v={up.velocidade/1e3:.0f} km/s, B={up.campo_mag*1e9:.1f} nT")
        print(f"Downstream: v={down.velocidade/1e3:.0f} km/s, B={down.campo_mag*1e9:.1f} nT")
        print(f"Razão de Compressão: {r:.2f}")
        
        delta = solver.eficiencia_aceleracao_dsa(r, 90)
        print(f"Índice Espectral Esperado (SEP): E^(-{delta:.2f})")
        
    except Exception as e:
        print(f"Erro no solver: {e}")
