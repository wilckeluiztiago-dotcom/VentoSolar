# Super Modelo Vento Solar Tsallis & SEP (Fase 2)

## Autor
**Luiz Tiago Wilcke**

## Visão Geral
Este projeto implementa uma simulação avançada do Vento Solar e de Partículas Energéticas Solares (SEPs), utilizando a mecânica estatística não-extensiva de Tsallis. O modelo aborda a física do plasma heliosférico desde a coroa solar até 1 UA e além, incorporando efeitos relativísticos, turbulência magnetohidrodinâmica (MHD) e aceleração de partículas em choques.

> **Status:** Fase 2 (High-Energy Physics & Relativistic Corrections) em desenvolvimento.

## Arquitetura do Sistema

O sistema é construído sobre uma base modular robusta em Python, dividida em camadas lógicas.

### 1. Núcleo Matemático (`nucleo/`)
Responsável pelas definições fundamentais de alta precisão.
*   `constantes.py`: Biblioteca completa de constantes físicas, fatores de conversão relativísticos e parâmetros astrofísicos (IAU/NIST).
*   `matematica_avancada.py`: Implementação de funções especiais (Bessel, Gamma, Erro), tensores esféricos e álgebra-q de Tsallis generalizada.
*   `tsallis_dist.py`: Modelos de distribuição de probabilidade:
    *   **Tsallis q-Gaussian**: Para vento solar térmico/supratérmico.
    *   **Juttner-Tsallis**: Extensão relativística para partículas energéticas (v ~ c).
    *   **Kappa-Lorentzian**: Modelagem tradicional de space physics.
*   `configuracao.py`: Gerenciamento centralizado de parâmetros de simulação.

### 2. Física do Plasma (`fisica/`)
Modelos físicos teóricos que governam o ambiente.
*   `relatividade.py`: Cálculos de dinâmica relativística (Fator de Lorentz, Rigidez Magnética).
*   `frentes_choque.py`: Solucionador das condições de Rankine-Hugoniot para choques MHD (aceleração DSA).
*   `campo_magnetico.py`: Modelo Fisk/Parker com Folha de Corrente Heliosférica (HCS) e componente turbulenta slab/2D.
*   `turbulencia.py`: Espectros de potência (Kolmogorov/Kraichnan), escalas de correlação e cascata de energia.

### 3. Componentes do Vento Solar (`componentes/`)
*   `modelo_proton.py`: Populações múltiplas (Core, Halo, Beam).
*   `modelo_eletron.py`: Elétrons térmicos e supratérmicos (Strahl).
*   `modelo_sep.py`: Transporte focado de partículas energéticas, difusão quasilinear.
*   `interacoes.py`: Espalhamento onda-partícula (Pitch-angle scattering).

### 4. Simulação e Análise (`simulacao/`, `analise/`)
*   Solucionadores numéricos (RK4 adaptativo).
*   Diagnósticos espectrais e cálculo de momentos estatísticos.

### 5. Fronteiras Heliosféricas e Rádio (Fase 3 - `main_phase3.py`)
Expande a simulação para incluir a penetração de neutros interestelares e a formação de íons pickup.
*   **Neutros (ISN):** Modelo de gás frio com focalização gravitacional e ionização.
*   **Pickup Ions (PUIs):** Distribuição de íons criados por troca de carga, dominando a pressão na heliosfera externa.
*   **Rádio:** Simulação de *Type III Radio Bursts* rastreando feixes de elétrons.

## Funcionalidades Principais
*   **Distribuições não-Maxwellianas**: Captura precisa de caudas de alta energia.
*   **Dinâmica Relativística**: Correções essenciais para eventos SEP (> 10 MeV).
*   **Física de Choques**: Simulação de compressão e aceleração em CMEs.
*   **Interações Atômicas:** Seções de choque para interação plasma-neutros.
*   **Alta Precisão**: Uso de aritmética de ponto flutuante 64-bit e constantes de referência.

## Como Executar
```bash
# Fase 1: Simulação Térmica/Supratérmica
python3 principal/main.py

# Fase 2: Partículas Energéticas (SEP)
python3 main_phase2.py

# Fase 3: Fronteiras e Pickup Ions
python3 main_phase3.py
```

---
© 2026 Luiz Tiago Wilcke. Todos os direitos reservados.
