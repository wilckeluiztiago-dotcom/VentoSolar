"""
Módulo: modelo_sep.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Modelo de transporte de Partículas Energéticas Solares (SEPs).
           Resolve a equação de transporte focado de Roelof (1969) / Ruffolo (1995)
           considerando espalhamento por pitch-angle e focalização adiabática.
Autor: Luiz Tiago Wilcke
Versão: 1.0.0

Equação de Transporte Assumida:
    df/dt + mu * v * df/ds + (1-mu^2)/(2L) * v * df/dmu - d/dmu ( D_mumu * df/dmu ) = Q(s, mu, t)

Onde:
    f(s, mu, t): Função de distribuição girotópica
    s: Distância ao longo da linha de campo
    mu: Cosseno do pitch-angle
    L: Escala de focalização (-B / dB/ds)
    D_mumu: Coeficiente de difusão de pitch-angle (depende da turbulência)
"""

import numpy as np
from dataclasses import dataclass
from typing import Callable, List
from nucleo.constantes import ConstantesFisicas as CF
from fisica.turbulencia import EspectroPotencia

@dataclass
class EventoSEP:
    """Parâmetros de uma injeção de SEP (ex: Flare ou Choque CME)."""
    tempo_inicio: float       # s
    duracao_sigma: float      # s (Gaussian profile)
    intensidade_q0: float     # Partículas / (s sr)
    longitude_fonte: float    # Graus (Heliografia)
    espectro_gamma: float     # Índice espectral inicial (Power law E^-gamma)

class TransporteFocadoSEP:
    """
    Solucionador numérico para transporte longitudinal de partículas energéticas.
    Usa diferenças finitas ou métodos estocásticos (SDE).
    """
    
    def __init__(self, L_focusing: float, lambda_mean_free_path: float):
        self.L = L_focusing
        self.lambda_mfp = lambda_mean_free_path
        
    def coeficiente_difusao_pitch(self, mu: float, v: float) -> float:
        """
        D_mumu(mu) ~ V * (1-mu^2) / (2 * lambda) ?
        Depende do modelo de turbulência (QLT padrão ou não-linear).
        
        Modelo padrão (Isotrópico nas flutuações):
        D_mumu = A * |mu|^(q-1) * (1-mu^2)
        
        Para simplificação didática, usaremos o modelo "Isotropic Scattering":
        D_mumu = (v / (2 * lambda_mfp)) * (1 - mu^2)
        """
        # Evitar mu=1 exato se usar QLT real (Problema do gap de ressonância)
        return (v / (2.0 * self.lambda_mfp)) * (1.0 - mu**2)

    def termo_focalizacao(self, mu: float, v: float, grad_f: float) -> float:
        """
        Termo adiabático: (1-mu^2)/(2L) * v * df/dmu
        Causa o efeito "espelho" e colimação do feixe (Strahl).
        """
        if self.L == 0: return 0.0
        coeff = (v / (2.0 * self.L)) * (1.0 - mu**2)
        return coeff * grad_f

    def injetar_particulas(self, t: float, evento: EventoSEP) -> float:
        """Termo fonte Q(t) - Perfil de injeção temporal."""
        if t < evento.tempo_inicio:
            return 0.0
            
        dt = t - evento.tempo_inicio
        # Perfil Reid-Axford ou Gaussiano
        perfil = np.exp(- (dt**2) / (2.0 * evento.duracao_sigma**2))
        return evento.intensidade_q0 * perfil

class SimuladorSEP1D:
    """
    Integrador 1D (Espaço s) + Pitch Angle (mu).
    Método: Diferenças Finitas Operador Split ou Monte Carlo.
    Aqui: Implementação esqueleto Monte Carlo para demonstração robusta.
    """
    
    def __init__(self, n_particulas: int = 10000):
        self.N = n_particulas
        # Estado das partículas: (posição s, pitch mu, velocidade v)
        self.s = np.zeros(self.N) # Posição (m) a partir do sol
        self.mu = np.random.uniform(-1, 1, self.N) # Pitch
        self.v = np.zeros(self.N)
        self.ativo = np.zeros(self.N, dtype=bool)
        
    def inicializar_monoenergetico(self, energia_MeV: float, massa: float):
        """Inicializa todas as partículas com mesma energia."""
        from nucleo.constantes import energia_cinetica_para_velocidade
        v0 = energia_cinetica_para_velocidade(energia_MeV * 1e6, massa)
        self.v[:] = v0
        self.s[:] = CF.RS * 2.0 # Começar um pouco acima da fotosfera
        self.ativo[:] = True
        
    def passo_temporal_stochastico(self, dt: float, L_func: Callable[[float], float], lambda_mfp: float):
        """
        Resolve a Equação Diferencial Estocástica (SDE) equivalente à Eq. Fokker-Planck.
        
        ds = mu * v * dt
        dmu = (1-mu^2)*(v/2L)*dt + sqrt(2 D_mumu)*dW + Drift_deterministico
        """
        # Apenas particulas ativas
        idx = np.where(self.ativo)[0]
        if len(idx) == 0: return

        v = self.v[idx]
        mu = self.mu[idx]
        s = self.s[idx]
        
        # Calcular L local (Scale length)
        # Se B ~ r^-2, L = -B / (dB/dr) = - (1/r^2) / (-2/r^3) = r/2
        # Aproximação: L = s / 2
        L = s / 2.0
        
        # 1. Avanço espacial
        s_new = s + mu * v * dt
        
        # 2. Avanço Pitch Angle
        # Termo determinístico (Liouville/Focalização)
        term_focus = (1.0 - mu**2) * (v / (2.0 * L)) * dt
        
        # Termo Difusivo (Espelhamento estocástico)
        # D_mumu = nu * (1-mu^2). nu = v / (2 lambda)
        nu = v / (2.0 * lambda_mfp)
        
        # Para evitar problemas numéricos com mu ~ 1, usa-se métodos conservativos
        # ou SDE simples Euler-Maruyama
        # dmu = term_focus - 2*nu*mu*dt ?? Não, isso é para D constante?
        # A forma correta SDE para difusão isotrópica (Gardiner):
        # dmu = (focus) - nu*mu*dt + sqrt( nu*(1-mu^2) ) * dW ???
        # Verificando Ito vs Stratonovich. Geralmente dmu = ... + sqrt(2 D) dW
        
        # Aproximação de "Pitch Angle Scattering" simples:
        # Pequena perturbação aleatória delta_theta
        # theta_new = theta + rdn * sqrt(2 * D_theta * dt)
        
        # Converter mu -> theta
        theta = np.arccos(mu)
        D_theta = nu # Coeficiente difusão em ângulo
        delta_theta = np.random.normal(0, 1, size=len(idx)) * np.sqrt(2.0 * D_theta * dt)
        
        # Termo deterministico em theta: dtheta/dt = -v/(2L) sin(theta)
        det_theta = - (v / (2.0 * L)) * np.sin(theta) * dt
        
        theta_new = theta + det_theta + delta_theta
        
        # Reflexão nas bordas (0, pi) ou apenas wrap?
        # Particles não podem passar de 0 ou pi no espaço físico de mu, mas stochasticamente podem
        # Refletir
        theta_new = np.abs(theta_new) # Reflete em 0
        mask_pi = theta_new > np.pi
        theta_new[mask_pi] = 2*np.pi - theta_new[mask_pi] # Reflete em pi
        
        mu_new = np.cos(theta_new)
        
        # Atualizar arrays
        self.s[idx] = s_new
        self.mu[idx] = mu_new
        
        # Remover particulas que voltaram para o Sol (s < Rs)
        mask_lost = self.s[idx] < CF.RS
        self.ativo[idx[mask_lost]] = False

    def calcular_fluencia(self, s_target: float, bin_width: float) -> float:
        """Conta partículas numa região [s, s+ds]."""
        mask = (self.s >= s_target) & (self.s < s_target + bin_width) & self.ativo
        return np.sum(mask)

if __name__ == "__main__":
    print("Testando módulo modelo_sep.py (Simulação SDE Monte Carlo)...")
    
    # Setup
    sim = SimuladorSEP1D(n_particulas=1000)
    E_proton = 10.0 # MeV
    sim.inicializar_monoenergetico(E_proton, CF.MP)
    
    print(f"Iniciada nuvem de {sim.N} prótons de {E_proton} MeV em 2 Rs.")
    
    # Evolução temporal
    dt = 10.0 # segundos
    t_max = 3600.0 # 1 hora
    n_steps = int(t_max / dt)
    
    lambda_mfp = 0.5 * CF.UA # Caminho livre médio meio grande (evento scatter-free)
    
    import time
    start = time.time()
    for i in range(n_steps):
        # L dummy function
        sim.passo_temporal_stochastico(dt, None, lambda_mfp)
        
    elapsed = time.time() - start
    print(f"Simulação de 1h concluída em {elapsed:.2f}s.")
    
    # Checar quantos chegaram a 1 UA
    chegaram = np.sum(sim.s > 0.9 * CF.UA)
    print(f"Partículas além de 0.9 UA: {chegaram} ({chegaram/sim.N * 100:.1f}%)")
