"""
Módulo: main_phase3.py
Descrição: Orquestrador da Fase 3 - Fronteiras Heliosféricas e Rádio.
           Simula a distribuição de neutros, íons pickup e gera perfis radiais globais.
Autor: Luiz Tiago Wilcke
"""

import sys
import os
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(os.getcwd())

from nucleo.constantes import ConstantesFisicas as CF
from componentes.modelo_neutros import InterstellarNeutrals
from componentes.pickup_ions import PickupIonModel
from fisica.emissao_radio import RadioEmission

def main():
    print("=================================================================")
    print("   SUPER MODELO VENTO SOLAR TSALLIS - FASE 3 (FRONTEIRAS)")
    print("   Autor: Luiz Tiago Wilcke")
    print("=================================================================")
    
    # 1. Configuração do Meio Interestelar (LISM)
    print("\n[1/4] Inicializando Meio Interestelar Local (LISM)...")
    isn = InterstellarNeutrals(n_inf=0.1e6, v_inf=26e3) # 0.1 cm-3, 26 km/s
    pui_model = PickupIonModel(isn)
    
    # 2. Perfil Radial: Neutros e PUIs (0.1 a 50 UA)
    print("\n[2/4] Calculando densidades heliosféricas (até 50 UA)...")
    r_grid = np.linspace(0.1, 50.0, 200) * CF.UA
    
    dens_neutros = []
    dens_pui = []
    razao_pui_sw = []
    
    n_sw_1au = 5e6 # 5 cm-3
    v_sw = 450e3   # 450 km/s
    
    total_steps = len(r_grid)
    for idx, r in enumerate(r_grid):
        if idx % 50 == 0: print(f"      Calculando r = {r/CF.UA:.1f} UA...")
        
        # Densidade Neutros
        n_n = isn.densidade_fria(r, 0.0) # Upstream (Nose)
        
        # Densidade PUI
        n_p = pui_model.densidade_pui_steady_state(r, 0.0, n_sw_1au, v_sw)
        
        # Densidade Solar Wind (1/r^2)
        n_sw_local = n_sw_1au * (CF.UA / r)**2
        
        dens_neutros.append(n_n)
        dens_pui.append(n_p)
        razao_pui_sw.append(n_p / n_sw_local)
        
    # 3. Perfis de Rádio (Type III Burst)
    print("\n[3/4] Simulando assinatura de Rádio (Type III Burst)...")
    re = RadioEmission()
    ts, fs = re.simular_burst_type_iii(2*CF.RS, 0.3*CF.C_LUZ)
    
    # 4. Plotagem
    print("\n[4/4] Gerando gráficos Fase 3...")
    
    # Gráfico 1: PUI e Neutros vs Distância
    plt.figure(figsize=(10, 6))
    r_au = r_grid / CF.UA
    plt.plot(r_au, np.array(dens_neutros)/1e6, 'g--', label='Hidrogênio Neutro (LISM)')
    plt.plot(r_au, np.array(dens_pui)/1e6, 'r-', linewidth=2, label='Ions Pickup (PUI)')
    
    # Adicionar SW escalado para comparação (log)
    # plt.plot(r_au, 5.0 / r_au**2, 'b:', label='Vento Solar Térmico')
    
    plt.yscale('log')
    plt.xlabel('Distância Heliocêntrica [UA]')
    plt.ylabel('Densidade [cm^-3]')
    plt.title('Estrutura Heliosférica: Neutros e Pickup Ions')
    plt.legend()
    plt.grid(True, which="both", alpha=0.5)
    plt.savefig('resultados/perfil_pui_fase3.png', dpi=300)
    print("      Salvo: resultados/perfil_pui_fase3.png")
    
    # Gráfico 2: Razão PUI/SW
    plt.figure(figsize=(10, 6))
    plt.plot(r_au, np.array(razao_pui_sw) * 100.0, 'k-', linewidth=2)
    plt.xlabel('Distância [UA]')
    plt.ylabel('Razão PUI / Vento Solar [%]')
    plt.title('Domínio dos Pickup Ions na Heliosfera Externa')
    plt.grid(True)
    plt.savefig('resultados/razao_pui_fase3.png', dpi=300)
    print("      Salvo: resultados/razao_pui_fase3.png")
    
    # Gráfico 3: Dynamic Spectrum Rádio
    plt.figure(figsize=(10, 6))
    plt.plot(ts/60.0, fs/1e6, 'b-', linewidth=2)
    plt.xlabel('Tempo desde injeção [min]')
    plt.ylabel('Frequência [MHz]')
    plt.yscale('log')
    plt.title('Type III Radio Burst (Simulado)')
    plt.grid(True, which="both")
    # Inverter eixo Y (frequência cai com tempo)
    plt.gca().invert_yaxis()
    plt.savefig('resultados/radio_burst_fase3.png', dpi=300)
    print("      Salvo: resultados/radio_burst_fase3.png")

if __name__ == "__main__":
    main()
