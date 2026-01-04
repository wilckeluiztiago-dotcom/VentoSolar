"""
Módulo: matematica_avancada.py
Projeto: Super Modelo Vento Solar Tsallis (Fase 2)
Descrição: Biblioteca de funções matemáticas especiais, álgebra-q avançada e cálculo tensorial 
           para suporte a modelos físicos complexos de plasma e turbulência.
Autor: Luiz Tiago Wilcke
Versão: 2.1.0

Conteúdo:
    - Funções da Álgebra de Tsallis (q-log, q-exp) com suporte a tensores.
    - Funções Especiais (Bessel, Gamma, Erro, Mittag-Leffler).
    - Operadores Diferenciais Vetoriais em Coordenadas Curvilíneas (Esféricas).
    - Suporte a tensores de pressão anisotrópica.

Dependências:
    - NumPy
    - SciPy.special
"""

import numpy as np
from scipy.special import gamma, kn, iv  # Bessel functions (modificada 2a especie e 1a especie)
from scipy.special import erf, erfc
from typing import Union, Tuple, List, Optional
import warnings

# ==============================================================================
# 1. ÁLGEBRA NÃO-EXTENSIVA (TSALLIS) AVANÇADA
# ==============================================================================

def q_logaritmo(x: Union[float, np.ndarray], q: float) -> Union[float, np.ndarray]:
    """
    Calcula o q-logaritmo generalizado ln_q(x).
    
    Definição:
        ln_q(x) = (x^(1-q) - 1) / (1-q) para q != 1
        ln_1(x) = ln(x)
        
    Propriedades:
        - Inversa da q-exponencial.
        - Pseudo-aditividade: ln_q(xy) = ln_q(x) + ln_q(y) + (1-q)ln_q(x)ln_q(y)
    
    Args:
        x: Valor de entrada (deve ser positivo).
        q: Índice entrópico de Tsallis.
        
    Returns:
        Valor do q-logaritmo.
    """
    x = np.array(x, dtype=np.float64) if not np.isscalar(x) else x
    
    # Verificar domínio
    if np.any(x <= 0):
        # Tratar zeros ou negativos: ln_q(0) -> -inf se q<1, -1/(1-q) se q>1?
        # Por segurança física (densidades), emitir aviso e usar epsilon
        warnings.warn("Valores não-positivos encontrados em q_logaritmo. Usando epsilon.", RuntimeWarning)
        x = np.maximum(x, 1e-30)

    if  abs(q - 1.0) < 1e-6:
        return np.log(x)
    
    return (np.power(x, 1.0 - q) - 1.0) / (1.0 - q)

def q_exponencial(x: Union[float, np.ndarray], q: float) -> Union[float, np.ndarray]:
    """
    Calcula a q-exponencial generalizada exp_q(x).
    
    Definição:
        exp_q(x) = [1 + (1-q)x]^(1/(1-q))_+
        Onde [z]_+ = max(0, z) é a função cut-off de Tsallis.
        
    Args:
        x: Argumento adimensinal.
        q: Índice entrópico.
        
    Returns:
        Valor da q-exponencial. Se a base [1 + (1-q)x] <= 0, retorna 0.
    """
    if abs(q - 1.0) < 1e-6:
        return np.exp(x)
    
    base = 1.0 + (1.0 - q) * x
    inv_expoente = 1.0 / (1.0 - q)
    
    if np.isscalar(x):
        return max(0.0, base) ** inv_expoente if base > 0 else 0.0
    else:
        resultado = np.zeros_like(x, dtype=np.float64)
        mask = base > 0
        resultado[mask] = np.power(base[mask], inv_expoente)
        return resultado

def q_produto_tensor(A: np.ndarray, B: np.ndarray, q: float) -> np.ndarray:
    """
    Realiza o produto deformado de Tsallis elemento a elemento para tensores/arrays.
    Isso NÃO é multiplicação matricial, mas sim a operação algébrica de Tsallis.
    
    A (x)_q B = [A^(1-q) + B^(1-q) - 1]^(1/(1-q))
    
    Útil para composição de subsistemas estatisticamente independentes no sentido não-extensivo.
    """
    if abs(q - 1.0) < 1e-6:
        return A * B
        
    # Validar entradas positivas
    if np.any(A <= 0) or np.any(B <= 0):
         warnings.warn("q_produto_tensor requer entradas positivas.", RuntimeWarning)
         
    termoA = np.power(np.maximum(A, 1e-30), 1.0 - q)
    termoB = np.power(np.maximum(B, 1e-30), 1.0 - q)
    soma = termoA + termoB - 1.0
    
    # Aplicar cut-off se necessário (embora produto de positivos deva ser positivo para q<1?)
    # A fórmula geral requer cuidado com o sinal do expoente 1/(1-q).
    
    mask = soma > 0
    res = np.zeros_like(soma)
    res[mask] = np.power(soma[mask], 1.0 / (1.0 - q))
    return res

# ==============================================================================
# 2. FUNÇÕES ESPECIAIS PARA FÍSICA DE PLASMA
# ==============================================================================

def funcao_bessel_k(n: float, x: Union[float, np.ndarray]) -> Union[float, np.ndarray]:
    """
    Função de Bessel Modificada de Segunda Espécie K_n(x).
    Essencial para distribuições relativísticas (Juttner, Kappa Relativístico).
    
    Wrapper em torno de scipy.special.kn com tratamento de erros.
    """
    # K_n(x) diverge para x -> 0.
    x_safe = np.maximum(x, 1e-10)
    return kn(n, x_safe)

def funcao_erro_complementar(x: Union[float, np.ndarray]) -> Union[float, np.ndarray]:
    """Wrapper para math.erfc."""
    return erfc(x)

def gamma_function(z):
    """Função Gamma de Euler."""
    return gamma(z)

# ==============================================================================
# 3. CÁLCULO VETORIAL E TENSORIAL (COORDENADAS ESFÉRICAS)
# ==============================================================================

class TensoresEsfericos:
    """
    Utilitários para operações diferenciais em coordenadas esféricas (r, theta, phi).
    Assumindo simetria azimutal (d/dphi = 0) em muitos casos simplificados.
    """
    
    @staticmethod
    def divergente_r(Ar: np.ndarray, r: np.ndarray) -> np.ndarray:
        """
        Calcula o divergente da componente radial de um vetor A = (Ar, 0, 0).
        div A = (1/r^2) d(r^2 Ar)/dr
        """
        dr = np.gradient(r)
        d_func = np.gradient(r**2 * Ar, r, edge_order=2)
        
        with np.errstate(divide='ignore', invalid='ignore'):
            div = (1.0 / r**2) * d_func
            div[r==0] = 0 # Singularidade na origem
            
        return div
    
    @staticmethod
    def gradiente_escalar(f: np.ndarray, r: np.ndarray) -> np.ndarray:
        """
        Calcula gradiente radial df/dr.
        """
        return np.gradient(f, r, edge_order=2)
    
    @staticmethod
    def rotacional_theta(Ar: np.ndarray, Aphi: np.ndarray, r: np.ndarray, theta: float = np.pi/2) -> np.ndarray:
        """
        Componente theta do rotacional (curl A)_theta.
        (curl A)_theta = (1/r sin t) dAr/dphi - (1/r) d(r Aphi)/dr
        Assumindo d/dphi = 0 (simetria axial).
        => -(1/r) d(r Aphi)/dr
        """
        termo = np.gradient(r * Aphi, r, edge_order=2)
        return -(1.0 / np.maximum(r, 1e-10)) * termo

    @staticmethod
    def tensor_pressao_isotropico(p_scalar: float) -> np.ndarray:
        """Retorna tensor de pressão P_ij = p * delta_ij (3x3)."""
        return p_scalar * np.eye(3)
        
    @staticmethod
    def tensor_pressao_anisotropico(p_par: float, p_perp: float, B_versor: np.ndarray) -> np.ndarray:
        """
        Retorna tensor de pressão girotropico:
        P = p_perp * I + (p_par - p_perp) * b b^T
        
        Args:
            p_par: Pressão paralela ao campo magnético.
            p_perp: Pressão perpendicular.
            B_versor: Vetor unitário do campo magnético (3,).
        """
        I = np.eye(3)
        bb = np.outer(B_versor, B_versor)
        return p_perp * I + (p_par - p_perp) * bb

# ==============================================================================
# TESTES DE UNIDADE
# ==============================================================================

if __name__ == "__main__":
    print("Testando matematica_avancada.py...")
    
    # Teste q-exp e q-log inversos
    q_test = 1.5
    x_val = 2.5
    
    y = q_exponencial(x_val, q_test)
    x_recup = q_logaritmo(y, q_test)
    
    print(f"Teste q-Inversa (q={q_test}): x={x_val} -> exp_q -> {y:.4f} -> log_q -> {x_recup:.4f}")
    assert abs(x_val - x_recup) < 1e-5, "Falha na inversão q-log/q-exp"
    
    # Teste Bessel K2 (usada em distribuições relativísticas)
    k2_val = funcao_bessel_k(2, 1.0)
    print(f"Bessel K_2(1.0) = {k2_val:.5f}")
    assert k2_val > 0, "Bessel K deve ser positivo"
    
    print("Módulo aprovado.")
