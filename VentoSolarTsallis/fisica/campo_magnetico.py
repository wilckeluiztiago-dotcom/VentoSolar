"""
Módulo: campo_magnetico.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Modelos avançados do campo magnético heliosférico.
           Suporta Espiral de Parker padrão, Campo de Fisk (latitudinal),
           Folha de Corrente Heliosférica (HCS) e acoplamento com turbulência.
Autor: Luiz Tiago Wilcke
Versão: 2.0.0 (Refatorado)
"""

import numpy as np
from dataclasses import dataclass
from nucleo.constantes import ConstantesFisicas as CF
from nucleo.matematica_avancada import TensoresEsfericos

# Reexportando modelo simples da fase 1 se necessário, mas reimplementando melhor aqui.

@dataclass
class ConfiguracaoCampo:
    B_superficie: float = 1.0e-4 # Tesla (1 Gauss)
    velocidade_rotacao_solar: float = 2.7e-6 # rad/s
    raio_referencia: float = CF.RS # Raio fonte
    tilt_dipolo: float = np.radians(10.0) # Inclinação do dipolo magnético (para HCS)

class CampoMagneticoHeliosferico:
    """
    Classe principal para cálculo do vetor campo magnético B(r, theta, phi).
    """
    
    def __init__(self, config: ConfiguracaoCampo):
        self.cfg = config
        
    def parker_spiral_vector(self, r: float, theta: float, phi: float, v_sw: float) -> np.ndarray:
        """
        Retorna o vetor B = (Br, Btheta, Bphi) no modelo Parker padrão.
        
        Br = B0 * (R0/r)^2
        Btheta = 0
        Bphi = -Br * (Omega * r * sin(theta) / V_sw)
        
        Args:
            r: Distância radial [m]
            theta: Colatitude [rad] (0 no polo Norte)
            phi: Longitude [rad] (não usado no Parker axisimétrico)
            v_sw: Velocidade do vento solar [m/s]
        """
        if r < self.cfg.raio_referencia:
            # Interior da fonte (não físico neste modelo, retornar dipolar simples ou zero)
            return np.zeros(3)
            
        razao_r = (self.cfg.raio_referencia / r)**2
        Br = self.cfg.B_superficie * razao_r
        
        # Correção de sinal por hemisfério (HCS simplificada)
        # Se theta > pi/2 (Hemisfério Sul), campo inverte em ciclos solares específicos
        # Vamos assumir A+ (Norte outward)
        sinal = np.sign(np.cos(theta)) # +1 Norte, -1 Sul (para dipolo alinhado)
        # Na verdade, Parker spiral B_r deve seguir o sinal dos buracos coronais
        # Vamos usar um modelo simples: Br positivo no norte
        
        Br_loc = Br * sinal
        
        sin_theta = np.sin(theta)
        omeg_r_v = (self.cfg.velocidade_rotacao_solar * r * sin_theta) / v_sw
        
        Bphi = -Br_loc * omeg_r_v
        Btheta = 0.0
        
        return np.array([Br_loc, Btheta, Bphi])
    
    def modelo_hcs(self, r: float, theta: float, phi: float, v_sw: float) -> float:
        """
        Modula o campo magnético baseado na Folha de Corrente Heliosférica (Ballerina Skirt).
        Retorna fator multiplicativo (-1 ou +1) dependendo da posição relativa à HCS.
        """
        # Posição da folha de corrente neutra theta_cs(phi, r)
        # theta_cs = pi/2 + alpha * sin(phi - Omega*r/V + phi0)
        
        alpha = self.cfg.tilt_dipolo
        argumento = phi - (self.cfg.velocidade_rotacao_solar * r / v_sw)
        
        theta_hcs = np.pi/2.0 + alpha * np.sin(argumento)
        
        # Se theta local < theta_hcs -> Norte magnético (assumindo polaridade +)
        # Se theta local > theta_hcs -> Sul magnético (assumindo polaridade -)
        
        # Suavização com tangente hiperbólica (Espessura da folha ~ L)
        L_thickness = 0.05 * r # Espessura aumenta com r
        
        diff = theta - theta_hcs
        # Polaridade: Norte (+), Sul (-)
        # theta cresce para o sul (0 no norte)
        # Se theta < theta_hcs (estamos "acima" da folha, Norte), queremos +1
        # Se theta > theta_hcs (estamos "abaixo", Sul), queremos -1
        # diff = theta - theta_hcs. Se diff < 0 -> Norte. Se diff > 0 -> Sul.
        # Então func deve ser -sign(diff)
        
        val = -np.tanh(diff * 10.0) # Fator 10 controla a "dureza" da transição
        
        return val

    def obter_magnitude(self, r: float, theta: float, v_sw: float) -> float:
        """Calcula |B| escalar."""
        vec = self.parker_spiral_vector(r, theta, 0, v_sw) # phi irrelevante para magnitude no Parker
        return np.linalg.norm(vec)

# ==============================================================================
# TESTES
# ==============================================================================
if __name__ == "__main__":
    print("Testando campo_magnetico.py (Fase 2)...")
    
    cfg = ConfiguracaoCampo()
    mag = CampoMagneticoHeliosferico(cfg)
    
    r_terra = CF.UA
    v_slow = 400e3
    
    # Vetor em 1 UA no equador
    v_B = mag.parker_spiral_vector(r_terra, np.pi/2, 0, v_slow)
    B_mag = np.linalg.norm(v_B)
    
    print(f"B em 1 UA (Equador): {B_mag*1e9:.2f} nT")
    print(f"Componentes [nT]: Br={v_B[0]*1e9:.2f}, Bt={v_B[1]*1e9:.2f}, Bp={v_B[2]*1e9:.2f}")
    
    # Ângulo da espiral (Garden hose angle)
    angle = np.arctan2(abs(v_B[2]), abs(v_B[0]))
    print(f"Ângulo de Parker: {np.degrees(angle):.1f} graus (Esperado ~45 em 1 UA)")
    
    # Teste HCS
    hcs_val = mag.modelo_hcs(r_terra, np.pi/2, 0, v_slow)
    print(f"Fator HCS no equador (phi=0): {hcs_val:.3f}")
