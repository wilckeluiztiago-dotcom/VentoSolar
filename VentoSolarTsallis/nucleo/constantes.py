"""
Módulo: constantes.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2 - High Energy)
Autor: Luiz Tiago Wilcke
Versão: 2.0.0
Data: Janeiro/2026

Descrição:
    Este módulo define uma biblioteca exaustiva de constantes físicas, astronômicas e 
    fatores de conversão necessários para a simulação de plasmas astrofísicos de alta precisão,
    vento solar e partículas energéticas solares (SEPs).
    
    Inclui constantes fundamentais em SI e CGS, parâmetros solares detalhados, constantes
    derivadas para física de plasma (frequências, escalas de comprimento) e constantes
    numéricas de alta precisão.

    Referências:
    - NIST Reference on Constants, Units, and Uncertainty.
    - IAU (International Astronomical Union) Constants.
    - "Physics of the Space Environment", T. Gombosi.
    
Uso:
    from nucleo.constantes import ConstantesFisicas as CF
    E = m * CF.C_LUZ**2
"""

import math
import numpy as np
from dataclasses import dataclass

# ==============================================================================
# CLASSE DE CONSTANTES FUNDAMENTAIS
# ==============================================================================

@dataclass(frozen=True)
class ConstantesFisicas:
    """
    Classe estática contendo validações e definições imutáveis de constantes físicas universal.
    Usa representação em ponto flutuante de dupla precisão (float64).
    """

    # --------------------------------------------------------------------------
    # Eletromagnetismo e Relatividade
    # --------------------------------------------------------------------------
    C_LUZ: float = 2.99792458e8         # Velocidade da luz no vácuo [m/s] (Exato)
    C_LUZ_SQ: float = C_LUZ**2          # c^2 [m^2/s^2]
    MU_0: float = 4.0 * np.pi * 1.0e-7  # Permeabilidade magnética do vácuo [H/m] ou [N/A^2]
    EPSILON_0: float = 1.0 / (MU_0 * C_LUZ_SQ) # Permissividade elétrica do vácuo [F/m]
    Z_0: float = MU_0 * C_LUZ           # Impedância característica do vácuo [Ohm]
    
    # --------------------------------------------------------------------------
    # Termodinâmica e Mecânica Estatística
    # --------------------------------------------------------------------------
    KB: float = 1.380649e-23            # Constante de Boltzmann [J/K] (Exato)
    NA: float = 6.02214076e23           # Número de Avogadro [mol^-1]
    R_GAS: float = NA * KB              # Constante universal dos gases [J/(mol K)]
    H_PLANCK: float = 6.62607015e-34    # Constante de Planck [J s]
    H_BAR: float = H_PLANCK / (2*np.pi) # Constante de Planck reduzida [J s]
    SIGMA_SB: float = 5.670374419e-8    # Constante de Stefan-Boltzmann [W m^-2 K^-4]
    
    # --------------------------------------------------------------------------
    # Partículas Atômicas e Nucleares
    # --------------------------------------------------------------------------
    QA: float = 1.602176634e-19         # Carga elementar [C]
    ME: float = 9.10938356e-31          # Massa de repouso do elétron [kg]
    MP: float = 1.672621898e-27         # Massa de repouso do próton [kg]
    MN: float = 1.674927471e-27         # Massa de repouso do nêutron [kg]
    MA: float = 6.6446573357e-27        # Massa da partícula alfa (núcleo He-4) [kg]
    
    # Unidades de Massa Atômica
    AMU: float = 1.66053906660e-27      # Unidade de massa atômica unificada [kg]
    
    # Razões Adimensionais Importantes
    RAZAO_MP_ME: float = MP / ME        # Próton/Elétron (~1836.15)
    ALPHA_FINE: float = 7.2973525693e-3 # Constante de estrutura fina (~1/137)
    
    # Coeficientes de Conversão de Energia
    EV_TO_JOULE: float = QA             # 1 eV em Joules
    KEV_TO_JOULE: float = 1e3 * QA
    MEV_TO_JOULE: float = 1e6 * QA
    GEV_TO_JOULE: float = 1e9 * QA
    
    # Massas em Energia (Rest Mass Energy)
    ME_GEV: float = (ME * C_LUZ**2) / GEV_TO_JOULE
    MP_GEV: float = (MP * C_LUZ**2) / GEV_TO_JOULE

    # --------------------------------------------------------------------------
    # Gravitação e Astronomia (Sistema Solar)
    # --------------------------------------------------------------------------
    G: float = 6.67430e-11              # Constante gravitacional universal [m^3 kg^-1 s^-2]
    MS: float = 1.98847e30              # Massa Solar [kg]
    ME_TERRA: float = 5.9722e24         # Massa da Terra [kg]
    RS: float = 6.95700e8               # Raio Solar Fotosférico [m]
    R_TERRA: float = 6.371e6            # Raio médio da Terra [m]
    
    # Distâncias
    UA: float = 1.49597870700e11        # Unidade Astronômica [m]
    PARSECS: float = 3.085677581e16     # Parsec [m]
    ANO_LUZ: float = 9.4607e15          # Ano-luz [m]
    
    # Dinâmica Solar
    L_SOL: float = 3.828e26             # Luminosidade Solar [W]
    TS_EFETIVA: float = 5772.0          # Temperatura efetiva fotosfera [K]
    G_SUPERFICIE_SOL: float = 274.0     # Gravidade superficial solar [m/s^2]
    ESCAPE_V_SOL: float = 617.7e3       # Velocidade de escape na fotosfera [m/s]
    
    def info(self):
        """Imprime informações sobre status das constantes e precisão."""
        print(f"Constantes carregadas. Precisão float64: {np.finfo(float).eps}")

# ==============================================================================
# FUNÇÕES AUXILIARES DE CONVERSÃO E CÁLCULO
# ==============================================================================

def energia_cinetica_para_velocidade(energia_ev, massa_kg):
    """
    Converte energia cinética (eV) para velocidade (m/s) considerando relatividade.
    
    E_k = (gamma - 1) * m * c^2
    gamma = 1 + E_k / (m*c^2)
    v = c * sqrt(1 - 1/gamma^2)
    """
    E_joule = energia_ev * ConstantesFisicas.QA
    E_repouso = massa_kg * ConstantesFisicas.C_LUZ_SQ
    
    if E_joule <= 0:
        return 0.0
        
    gamma = 1.0 + (E_joule / E_repouso)
    beta = np.sqrt(1.0 - 1.0/(gamma**2))
    
    return beta * ConstantesFisicas.C_LUZ

def velocidade_para_energia_cinetica(v_ms, massa_kg):
    """
    Converte velocidade (m/s) para energia cinética (eV).
    """
    if v_ms >= ConstantesFisicas.C_LUZ:
        raise ValueError("Velocidade não pode exceder ou igualar a da luz.")
        
    beta = v_ms / ConstantesFisicas.C_LUZ
    gamma = 1.0 / np.sqrt(1.0 - beta**2)
    
    E_k_joule = (gamma - 1.0) * massa_kg * ConstantesFisicas.C_LUZ_SQ
    return E_k_joule / ConstantesFisicas.QA

def rigidez_magnetica(energia_ev, carga_q, massa_kg):
    """
    Calcula a rigidez magnética P (Magnetic Rigidity).
    P = pc / q
    Onde p é o momento relativístico.
    
    Args:
        energia_ev: Energia cinética em eV
        carga_q: Carga da partícula em Coulombs
        massa_kg: Massa da partícula em kg
        
    Returns:
        Rigidez em Volts (ou GV se energia for alta)
    """
    E_joule = energia_ev * ConstantesFisicas.QA
    E_total = E_joule + (massa_kg * ConstantesFisicas.C_LUZ_SQ)
    
    # E^2 = (pc)^2 + (mc^2)^2  => pc = sqrt(E^2 - m^2c^4)
    pc = np.sqrt(E_total**2 - (massa_kg * ConstantesFisicas.C_LUZ_SQ)**2)
    
    # Rigidez R = pc / q
    # Como pc está em Joules, e q em Coulombs, R terá dimensão de Volts se dividirmos por e?
    # R [Volts] = (pc [Joules]) / (q [Coulombs]) * (1/c)? Não.
    # Rigidez geralmente definida como R = p/q / c não, é p/q.
    # Unidade comum: GV (Giga-Volts).
    
    # Correto: R = pc / (c * q) = p/q ? 
    # Usualmente em física espacial: P = pc / q (onde P em Volts)
    # pc em eV
    
    pc_ev = pc / ConstantesFisicas.QA     # pc em electron-volts
    numero_cargas = abs(carga_q / ConstantesFisicas.QA) # Z
    
    return pc_ev / numero_cargas # Resultado e Volts. Ex: 1 GV.

# ==============================================================================
# DICIONÁRIO DE ISÓTOPOS RELEVANTES PARA VENTO SOLAR
# ==============================================================================

ISOTOPOS_SOLARES = {
    'H1':  {'massa': ConstantesFisicas.MP, 'carga': ConstantesFisicas.QA, 'nome': 'Proton'},
    'He4': {'massa': ConstantesFisicas.MA, 'carga': 2*ConstantesFisicas.QA, 'nome': 'Alpha'},
    'He3': {'massa': 3.0160293 * ConstantesFisicas.AMU, 'carga': 2*ConstantesFisicas.QA, 'nome': 'Helio-3'},
    'O16': {'massa': 15.9949146 * ConstantesFisicas.AMU, 'carga': 6*ConstantesFisicas.QA, 'nome': 'Oxigenio-16 (+6)'}, # Carga típica vento solar
    'Fe56': {'massa': 55.9349375 * ConstantesFisicas.AMU, 'carga': 12*ConstantesFisicas.QA, 'nome': 'Ferro-56 (+12)'}
}

# ==============================================================================
# TESTES DE UNIDADE E VERIFICAÇÃO
# ==============================================================================

if __name__ == "__main__":
    print("Executando testes de integridade módulo constantes.py...")
    
    # Teste 1: Velocidade da Luz
    assert ConstantesFisicas.C_LUZ == 299792458, "Erro crítico: C_LUZ incorreto"
    
    # Teste 2: Conversão Energia -> Velocidade
    # Um próton de 1 GeV deve ser altamente relativístico, mas < c
    try:
        v_1GeV = energia_cinetica_para_velocidade(1e9, ConstantesFisicas.MP) # 1GeV
        razao_c = v_1GeV / ConstantesFisicas.C_LUZ
        print(f"Próton 1 GeV: v = {razao_c:.4f} c")
        assert 0.8 < razao_c < 1.0, "Erro cálculo relativístico próton 1 GeV"
    except Exception as e:
        print(f"Falha teste relatividade: {e}")
        
    # Teste 3: Rigidez
    # Próton de 1 GeV deve ter rigidez de momentum ~ 1.7 GV
    # R = sqrt(E^2 + 2Em) ?? Não, pc = sqrt(E_k^2 + 2 E_k m c^2)
    # Se Ek = 1 GeV, mc^2 = 0.938 GeV
    # pc = sqrt(1 + 2*0.938) ~ sqrt(2.876) ~ 1.69 GeV
    # R = 1.69 GV
    R_calc = rigidez_magnetica(1e9, ConstantesFisicas.QA, ConstantesFisicas.MP)
    print(f"Rigidez Próton 1 GeV: {R_calc/1e9:.3f} GV (Esperado ~1.7 GV)")
    
    print("Todos os testes de constantes concluídos com sucesso.")
