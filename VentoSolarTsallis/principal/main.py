"""
Módulo: main.py
Descrição: Arquivo principal para execução do Super Modelo Vento Solar Tsallis.
Autor: Luiz Tiago Wilcke
"""

import sys
import os
import numpy as np

# Adicionar diretório raiz ao path
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from nucleo.configuracao import Configuracao
from nucleo.tsallis_dist import distribuicao_tsallis
from fisica.densidade import modelo_densidade_potencia
from fisica.velocidade import perfil_velocidade_parker
from fisica.temperatura import perfil_temperatura_polytropico
from visualizacao.plot_distribuicao import plotar_vdf, comparar_vdfs
from visualizacao.plot_radial import plotar_perfil_radial
from visualizacao.plot_tsallis import plotar_efeito_q

def main():
    print("==================================================")
    print("   SUPER MODELO VENTO SOLAR TSALLIS - v1.0")
    print("   Autor: Luiz Tiago Wilcke")
    print("==================================================")
    
    # 1. Configuração
    config = Configuracao()
    print(f"Configuração carregada: q_proton={config.q_proton}, q_eletron={config.q_eletron}")
    
    # Criar diretório de resultados
    os.makedirs("resultados", exist_ok=True)
    
    # 2. Simulação Radial (Steady State)
    print("\n[1/3] Calculando perfis radiais...")
    r_grid = config.obter_grade_radial()
    
    n_p = modelo_densidade_potencia(r_grid, n0=config.densidade_base)
    v_p_bulk = perfil_velocidade_parker(r_grid, v_final=700e3) # Vento rápido
    T_p = perfil_temperatura_polytropico(r_grid, T0=config.temp_base_proton)
    
    # Plotar perfis radiais
    plotar_perfil_radial(r_grid, n_p/1e6, 'Densidade', 'Perfil de Densidade de Prótons', 'cm^-3', 'resultados/perfil_densidade.png')
    plotar_perfil_radial(r_grid, v_p_bulk/1e3, 'Velocidade', 'Perfil de Velocidade de Bulk', 'km/s', 'resultados/perfil_velocidade.png')
    plotar_perfil_radial(r_grid, T_p, 'Temperatura', 'Perfil de Temperatura de Prótons', 'K', 'resultados/perfil_temperatura.png')
    
    # 3. Análise das Distribuições de Velocidade (VDF)
    print("\n[2/3] Analisando VDFs de Tsallis...")
    v_axis = np.linspace(-2000e3, 2000e3, 1000) # Grid de velocidade local
    
    # Comparar Maxwellian (q=1) vs Kappa/Tsallis (q=1.5)
    from nucleo.constantes import KB, MP
    v_th_1au = np.sqrt(2*KB*1e5/MP) # 100kK a 1AU
    
    f_maxwell = distribuicao_tsallis(v_axis, v_th_1au, 1.0)
    f_tsallis = distribuicao_tsallis(v_axis, v_th_1au, config.q_proton)
    
    comparar_vdfs(v_axis, [f_maxwell, f_tsallis], ['Maxwell-Boltzmann (q=1)', f'Tsallis (q={config.q_proton})'], 
                 'Comparação de Modelos Estáticos', 'resultados/vdf_comparacao.png')
                 
    plotar_efeito_q(v_axis, [1.0, 1.2, 1.5, 2.5], v_th_1au, 'resultados/efeito_q.png')
    
    # 4. Geração de Relatórios e Metadados
    print("\n[3/3] Finalizando e gerando README...")
    gerar_readme()
    print("Concluído! Verifique a pasta 'resultados' e o arquivo README.md.")

def gerar_readme():
    conteudo = """# Super Modelo Vento Solar Tsallis (SMVST)

## Autor
**Luiz Tiago Wilcke**

## Descrição
Este é um modelo matemático computacional avançado que simula a física do Vento Solar utilizando a mecânica estatística não-extensiva de Tsallis. O modelo captura características supratérmicas (caudas de alta energia) observadas nas funções de distribuição de velocidade das partículas (prótons, elétrons, alfas).

## Módulos do Sistema (25 Módulos)
O sistema é composto por uma arquitetura modular robusta:
1. **Núcleo**: Constantes, Configuração, Matemática-q, Derivadas, Integração.
2. **Física**: Plasma, Campo Magnético, Densidade, Velocidade, Temperatura.
3. **Componentes**: Modelos de Prótons, Elétrons e Alfas.
4. **Simulação**: Controle de Tempo, Espaço, Limitadores.
5. **Análise**: Estatística, Entropia.
6. **Visualização**: Plots de VDFs e Perfis Radiais.

## Resultados Gerados
Os gráficos gerados na pasta `resultados/` mostram:
- A evolução radial da densidade e temperatura desde a coroa até 1 UA.
- A clara diferença entre a estatística clássica de Boltzmann e a de Tsallis, evidenciando as caudas supratérmicas.

## Como Executar
```bash
python3 principal/main.py
```

---
Desenvolvido com Python e NumPy/Matplotlib.
"""
    with open("README.md", "w") as f:
        f.write(conteudo)

if __name__ == "__main__":
    main()
