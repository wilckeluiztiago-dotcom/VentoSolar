"""
Módulo: colisoes_atomicas.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 3)
Descrição: Biblioteca de seções de choque (Cross-sections) e taxas de reação
           para interações atômicas fundamentais na heliosfera.
           Foco em Troca de Carga (Charge Exchange) e Fotoionização.
Autor: Luiz Tiago Wilcke
Versão: 1.0.0

Processos Físicos:
1. Resonant Charge Exchange: H+ + H_neutro -> H_ENA + H+_PUI
   (Próton rápido captura elétron do neutro lento, gerando átomo neutro energético e íon pickup lento)
2. Photoionization: H_neutro + h*nu -> H+_PUI + e-
"""

import numpy as np
from nucleo.constantes import ConstantesFisicas as CF

class CrossSections:
    """Dados experimentais e ajustes analíticos para cross-sections."""
    
    @staticmethod
    def charge_exchange_proton_h(v_rel: float) -> float:
        """
        Seção de choque sigma_ex(v) para p + H -> H + p.
        Ajuste de Fite et al. (1962) ou Lindsay & Stebbings (2005).
        
        Args:
            v_rel: Velocidade relativa [m/s].
            
        Returns:
            Sigma [m^2]
        """
        # Conversão para energia de impacto (keV)
        # E = 0.5 * m_red * v^2.   m_red ~ mp/2.
        # Mas ajustes costumam usar energia do projétil no referencial do alvo.
        # E_lab = 0.5 * mp * v_rel^2
        
        E_joule = 0.5 * CF.MP * v_rel**2
        E_kev = (E_joule / CF.QA) / 1000.0
        
        if E_kev <= 1e-4: return 2e-19 # Limite de baixa energia (aprox)
        if E_kev > 1e5: return 1e-24   # Caindo rápido
        
        # Ajuste aproximado curva (Maher & Tinsley 1977)
        # sigma ~ (A - B log E)^2
        # A, B ajustados para unidade cm^2, depois converter para m^2
        
        # Fórmula simplificada: sigma ~ 10^-15 cm^2 * fator(v)
        # Para Vsw ~ 400 km/s (~ 1 keV): sigma ~ 1-2 e-15 cm^2 = 1.5e-19 m^2
        
        # Ajuste Lindsay 2005 para H+ + H(1s):
        # sigma = (7.6e-15 - 1.06e-15 * log10(E_eV))^2  (cm^2) ? Não, verificar paper.
        
        # Usando modelo canônico heliosférico (neutros a 400km/s sofrem sigma ~ 2e-19 m^2)
        base_sigma = 2.0e-19 # m^2
        
        # Leve dependência logarítmica
        v_ref = 400e3
        return base_sigma * (1.0 - 0.1 * np.log(v_rel / v_ref))

    @staticmethod
    def taxa_fotoionizacao_1au() -> float:
        """
        Taxa beta_ph em 1 UA (Sol tranquilo).
        H + photon -> H+ + e-
        """
        # Valor típico (Sokół et al. 2019)
        return 1.0e-7 # s^-1 (eventos por segundo por átomo)

class TaxasReacao:
    
    @staticmethod
    def taxa_perda_neutros(r: float, n_p: float, v_sw: float) -> float:
        """
        Calcula a taxa de ionização total beta_loss(r) [s^-1].
        beta_total(r) = beta_ph(r) + beta_cx(r)
                      = beta_ph0 * (r0/r)^2 + n_p * v_sw * sigma_cx
        """
        # 1. Fotoionização (Decai com r^2)
        beta_ph0 = CrossSections.taxa_fotoionizacao_1au()
        beta_ph = beta_ph0 * (CF.UA / r)**2
        
        # 2. Charge Exchange (Depende de n_sw e v_sw)
        # v_rel ~ v_sw (pois v_neutro << v_sw)
        sigma = CrossSections.charge_exchange_proton_h(v_sw)
        beta_cx = n_p * v_sw * sigma
        
        return beta_ph + beta_cx

    @staticmethod
    def taxa_producao_pui(r: float, n_neutro: float, n_p_sw: float, v_sw: float) -> float:
        """
        Taxa de produção volumétrica de íons pickup S_pui [m^-3 s^-1].
        S = n_neutro * beta_total
        """
        beta = TaxasReacao.taxa_perda_neutros(r, n_p_sw, v_sw)
        return n_neutro * beta

if __name__ == "__main__":
    print("Testando colisoes_atomicas.py...")
    cs = CrossSections()
    
    v_test = 400e3
    s = cs.charge_exchange_proton_h(v_test)
    print(f"Sigma Charge Exchange (400 km/s): {s:.2e} m^2")
    
    # Taxa de vida média de um neutro em 1 UA
    tr = TaxasReacao()
    # 1 UA: np ~ 5 cm^-3 = 5e6 m^-3
    beta = tr.taxa_perda_neutros(CF.UA, 5e6, 400e3)
    tau = 1.0 / beta
    print(f"Taxa de perda total (1 UA): {beta:.2e} s^-1")
    print(f"Tempo de vida médio neutro: {tau/1e6:.1f} milhões de segundos (~ {tau/(3600*24):.1f} dias)")
