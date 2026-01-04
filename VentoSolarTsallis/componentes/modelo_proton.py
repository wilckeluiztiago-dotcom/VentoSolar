"""
Módulo: modelo_proton.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Modelo avançado de prótons do vento solar com múltiplas populações:
           1. Core (Térmico, ~95% densidade, Maxwelliano ou q ~ 1)
           2. Halo (Supratérmico, ~4% densidade, Kappa/Tsallis q > 1)
           3. Beam/Strahl (Feixe alinhado ao campo, anistrópico)
           4. SEP (População energética transiente)
Autor: Luiz Tiago Wilcke
Versão: 2.0.0
"""

import numpy as np
from typing import List, Dict
from dataclasses import dataclass
from fisica.plasma import EspeciePlasma
from nucleo.constantes import ConstantesFisicas as CF
from nucleo.tsallis_dist import TsallisQGaussian, TsallisJuttner

@dataclass
class PopulacaoPlasma:
    """Define uma sub-população de uma espécie."""
    nome: str
    fracao_densidade: float # n_pop / n_total
    temperatura_par: float  # T_parallel
    temperatura_perp: float # T_perp
    drift_velocidade: float # v_drift relativa ao referencial do plasma (Alfven speed)
    q_tsallis: float        # Parâmetro não-extensivo

class ModeloProtonMultiPop(EspeciePlasma):
    """
    Gerencia a distribuição combinada de prótons.
    f_total(v) = Sum( n_i * f_i(v) )
    """
    
    def __init__(self):
        super().__init__("Proton", CF.MP, CF.QA, q_tsallis=1.0) # Base q=1 dummy
        self.populacoes: List[PopulacaoPlasma] = []
        
        # Configuração padrão (Vento Rápido típico a 1 AU)
        # Marsch et al. (1982)
        self.adicionar_populacao("Core", 0.95, 2.0e5, 2.0e5, 0.0, 1.0) # Maxwelliano isotrópico
        self.adicionar_populacao("Halo", 0.05, 1.0e6, 1.0e6, 0.0, 1.5) # Quente Tsallis
        # Beam frequentemente observado no vento rápido
        self.adicionar_populacao("Beam", 0.00, 1.0e6, 0.5e6, 1.5 * 50e3, 1.2) # Drift ~ 1.5 VA
        
    def adicionar_populacao(self, nome, fracao, Tpar, Tperp, v_drift, q):
        pop = PopulacaoPlasma(nome, fracao, Tpar, Tperp, v_drift, q)
        self.populacoes.append(pop)
        
    def funcao_distribuicao_total(self, v_grid: np.ndarray, n_total: float):
        """
        Retorna f(v_parallel) ou f(v) decomposta.
        Para simplificação 1D, assumimos v ao longo de B.
        """
        f_total = np.zeros_like(v_grid)
        
        for pop in self.populacoes:
            # Densidade da população
            n_pop = n_total * pop.fracao_densidade
            
            # Velocidade térmica paralela
            v_th = np.sqrt(2.0 * CF.KB * pop.temperatura_par / self.massa)
            
            # Distribuição
            # Usar Tsallis Q-Gaussian deslocada (Drift)
            # f(v) ~ [1 - (1-q)((v - v_drift)/vth)^2]...
            
            modelo = TsallisQGaussian(self.massa, pop.temperatura_par, pop.q_tsallis)
            
            # Calcular deslocado
            v_shifted = v_grid - pop.drift_velocidade
            
            # Obter forma e normalizar
            f_pop = modelo.pdf_velocidade(v_shifted)
            
            # Normalizar manualmente para n_pop
            # Integral(f_pop dv) deve ser n_pop
            norm = np.trapz(f_pop, v_grid)
            if norm > 0:
                f_pop = f_pop * (n_pop / norm)
                
            f_total += f_pop
            
        return f_total

    def temperatura_efetiva_total(self):
        """Calcula T média ponderada."""
        T_eff = 0.0
        weight = 0.0
        for pop in self.populacoes:
            # T_scalar = (Tpar + 2Tperp)/3
            T_scalar = (pop.temperatura_par + 2.0*pop.temperatura_perp) / 3.0
            T_eff += T_scalar * pop.fracao_densidade
            weight += pop.fracao_densidade
        return T_eff / weight

if __name__ == "__main__":
    print("Testando Modelo Proton Multi-População...")
    mp = ModeloProtonMultiPop()
    v = np.linspace(-1500e3, 1500e3, 1000)
    
    # Simular 1 UA, n = 5 cm^-3
    f = mp.funcao_distribuicao_total(v, 5.0e6)
    
    print(f"Populações: {len(mp.populacoes)}")
    print(f"Temperatura Efetiva: {mp.temperatura_efetiva_total():.2e} K")
    print(f"Pico da distribuição: {np.max(f):.2e}")
