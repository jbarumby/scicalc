"""NUMERIA P93-V129 -- biblioteca de aritmica racional exata.

Todas as quantidades certificadas deste modulo sao racionais exatas
(fractions.Fraction) ou inteiros: nenhuma comparacao de certificado
depende de ponto flutuante. Ponto flutuante/mpmath aparece apenas nos
probes de busca (contraexemplos), claramente rotulados como PROBE.

Conteudo:
  - cotas racionais exatas para exp(x), sqrt(m) (dirigidas para cima);
  - duplo fatorial impar (2n+1)!! exato;
  - Lema V129-B1: |j_n(x)| <= (x/2)^n * exp(x^2/(4n+6)) / (2n+1)!!;
  - Lema V129-B2: |j_n(x)| <= 1/sqrt(2n+1);
  - cauda de Legendre q da projecao Q600: soma de (2n+1)*cota_B1(n,x)
    para n >= n0, com resto geometrico certificado;
  - cota de Taylor V127: r(T) = 2*(1568/1000*T)^1200/1200!;
  - LDL^T exata sobre Q, inversa exata, norma de Frobenius^2 exata,
    pisos de Gershgorin intervalares;
  - lema do piso em blocos [[A,C],[C^T,D]] (verificado simbolicamente
    no relatorio; aqui somente as quantidades racionais).

Sem alteracao remota; sem replay historico em ponto flutuante.
"""
from fractions import Fraction as F
from math import factorial, isqrt
import sys as _sys
try:
    _sys.set_int_max_str_digits(0)  # fracoes exatas com inteiros longos
except AttributeError:
    pass

# ---------------------------------------------------------------------------
# Constantes documentadas do estado herdado (V124/V127/V128), exatas.
# ---------------------------------------------------------------------------

# a = 1568/1000 cota superior racional documentada em V127 (verify_skip.py):
# r(T) = 2*(F(1568,1000)*T)**1200 / factorial(1200).
A_V127 = F(1568, 1000)

# Bandas V124 (replay_symbol.py): 7 bandas em [0,4500].
BANDS = (F(0), F(500), F(1000), F(2000), F(3000), F(4000), F(4250), F(4500))
BAND_WIDTHS = tuple(BANDS[i + 1] - BANDS[i] for i in range(7))  # 500,500,1000,1000,1000,250,250

# Pesos direcionais V124/V46: seis primeiras bandas 1/1024, ultima 1 - 8/1024.
W_DIR = tuple([F(1, 1024)] * 6 + [1 - F(8, 1024)])

# Cap do simbolo (V127): |s| < 21; beta arquivado em (0,1) => |s - beta| < 22.
SYMBOL_CAP = F(21)
EFFECTIVE_SYMBOL_BOUND = F(22)

# Cap autenticado do precondicionador (verify_skip.py V127):
# 0 < R_frobenius_squared_exact < 10**114, ambas as paridades.
R_FROB2_CAP = F(10) ** 114
R_FROB_CAP = F(10) ** 57  # implicado por ||R||_F^2 < 10^114 (raiz quadrada p/ cima).

# Larguras exportadas V128 (README): estritamente abaixo de 3e-136 por entrada.
WIDTH_CAP_V128 = F(3, 10 ** 136)

# Pisos/limites do fluxo.
FLOOR_TARGET = F(23, 8192)          # piso conjunto condicional (premissa do fluxo)
B_BUDGET_V127 = F(1, 10 ** 80)      # ||B_[0,T]|| < 1e-80
D_BUDGET_V127 = F(1, 10 ** 165)     # ||D_[0,T]|| < 1e-165
PRECOND_BUDGET_V127 = F(1, 10 ** 22)  # perturbacao conjunta precondicionada < 1e-22

# Dimensoes documentadas (V128): B 612x50, D 50x50, por paridade.
N_HEAD = 600          # modos Legendre por paridade (graus < 1200 na paridade)
N_DIR = 12            # direcoes Q600 por paridade
N_MODES = 50          # modos novos n = 1200 + 2k + p, k = 0..49
N_A0 = N_HEAD + N_DIR  # 612 colunas de a0
GL_NODES_PER_PANEL = 144

# Grau inicial da cauda (Q600 remove graus < 1200 em cada paridade).
N_TAIL_START = 1200


# ---------------------------------------------------------------------------
# Funcoes elementares com cotas racionais exatas.
# ---------------------------------------------------------------------------

def exp_racional_upper(q: F, K: int = 40) -> F:
    """Cota superior EXATA racional para e^q, q >= 0 racional (qualquer magnitude).

    Para q <= 4: e^q = sum_{k<K} q^k/k! + e^xi * q^K/K! * (1 + q/(K+2) + ...),
    resto <= q^K/K! / (1 - q/(K+2)) para q < K+2 (majorante geometrico:
    (K+2)(K+3)...(K+1+j) >= (K+2)^j).
    Para q > 4: e^q = (e^{q/m})^m com m = ceil(q/4) => q/m <= 4, cota exata
    por (cota de e^{q/m})^m — potenciacao inteira exata, monotonia preserva
    a desigualdade.
    """
    assert q >= 0, "modulo para q >= 0"
    if q > 4:
        m = (q.numerator + 4 * q.denominator - 1) // (4 * q.denominator)
        y = q / m
        return exp_racional_upper(y, K=16) ** m
    assert q < K + 2, "aumentar K"
    s = F(0)
    term = F(1)
    for k in range(K):
        s += term
        term *= q / (k + 1)
    resto = q ** K / F(factorial(K)) * F(1) / (1 - q / (K + 2))
    return s + resto


def exp_racional_lower(q: F, K: int = 40) -> F:
    """Cota inferior EXATA racional para e^q (truncamento da serie)."""
    assert q >= 0
    s = F(0)
    term = F(1)
    for k in range(K):
        s += term
        term *= q / (k + 1)
    return s


def sqrt_racional_upper(m: int) -> F:
    """Cota superior racional exata para sqrt(m), m inteiro >= 0.

    isqrt(m*10^80)^2 <= m*10^80 < (isqrt+1)^2 => r = (isqrt+1)/10^40 > sqrt(m).
    """
    assert m >= 0
    s = isqrt(m * 10 ** 80)
    return F(s + 1, 10 ** 40)


def sqrt_racional_lower(m: int) -> F:
    """Cota inferior racional exata para sqrt(m), m > 0."""
    assert m > 0
    s = isqrt(m * 10 ** 80)
    return F(s, 10 ** 40)


def duplo_fatorial_impar(n: int) -> int:
    """(2n+1)!! = 1*3*5*...*(2n+1), exato."""
    r = 1
    for k in range(n + 1):
        r *= 2 * k + 1
    return r


# ---------------------------------------------------------------------------
# Lemas de Bessel (V129), avaliados em aritmetica racional exata.
# ---------------------------------------------------------------------------

def bessel_cota_B1(n: int, x: F, K: int = 40) -> F:
    """Cota superior exata racional do Lema V129-B1:

        |j_n(x)| <= x^n * e^{x^2/(4n+6)} / (2n+1)!!

    para x >= 0, n >= 0. Prova no relatorio (Secao 6): serie de J_{n+1/2}
    com |J_nu(x)| <= (x/2)^nu/Gamma(nu+1) * e^{x^2/(4(nu+1))} e a identidade
    Gamma(n+3/2) = (2n+1)!!*raiz(pi)/2^{n+1}. Checagem de nitidez: em x
    pequeno, j_n(x) ~ x^n/(2n+1)!! — a cota e assintoticamente exata.
    """
    assert n >= 0 and x >= 0
    df = F(duplo_fatorial_impar(n))
    expo = x * x / F(4 * n + 6)
    e_up = exp_racional_upper(expo, K=max(K, 8))
    if x == 0:
        return F(1) if n == 0 else F(0)
    return x ** n * e_up / df


def bessel_cota_B2(n: int) -> F:
    """Cota superior exata racional do Lema V129-B2: |j_n(x)| <= 1/sqrt(2n+1)."""
    return 1 / sqrt_racional_upper(2 * n + 1)


def bessel_cota_unida(n: int, x: F) -> F:
    """min(B1, B2): as duas cotas sao validas simultaneamente para todo x >= 0."""
    return min(bessel_cota_B1(n, x), bessel_cota_B2(n))


def cauda_legendre_q600(x: F, n0: int = N_TAIL_START, margem_seguranca: F = None) -> F:
    """Cota superior exata racional para

        T_x := sup_{u in [-1,1]} |parte de grau >= n0 (paridade casada) de e^{ixu}|
             <= sum_{n >= n0, n ≡ n0 (mod 2)} (2n+1) |j_n(x)|

    via a expansao de Legendre de e^{ixu} (Lema V129-L2 no relatorio) com
    |P_n| <= 1. Com t_n = (2n+1)*B1(n,x): t_{n+1}/t_n <= x/(2n+1) (o fator
    E_{n+1}/E_n <= 1), de modo que a serie e dominada pela geometrica de
    razao q = x/(2*n0+1) enquanto q < 1 e B1(n0,x) <= B2(n0):
        soma <= t_{n0} / (1 - q).
    """
    assert x >= 0
    if x == 0:
        # j_n(0) = 0 para n >= 1; n0 >= 1 => cauda nula.
        return F(0)
    q = x / F(2 * n0 + 1)
    if bessel_cota_B1(n0, x) <= bessel_cota_B2(n0) and q < 1:
        t_n0 = F(2 * n0 + 1) * bessel_cota_B1(n0, x)
        return t_n0 / (1 - q)
    # Regime de transicao (x grande): cota explicita por soma com corte.
    s = F(0)
    N_c = n0
    while (x / F(2 * (N_c + 2) + 1)) >= F(1, 2):
        N_c += 2
    for n in range(n0, N_c + 1, 2):
        s += F(2 * n + 1) * min(bessel_cota_B1(n, x), bessel_cota_B2(n))
    primeiro = F(2 * (N_c + 2) + 1) * min(bessel_cota_B1(N_c + 2, x),
                                          bessel_cota_B2(N_c + 2))
    s += primeiro / (1 - F(1, 2))
    return s


def r_taylor_v127(T: F) -> F:
    """r(T) = 2*(1568/1000 * T)^1200 / 1200!  (V127, exato)."""
    return 2 * (A_V127 * T) ** 1200 / F(factorial(1200), 1)


# ---------------------------------------------------------------------------
# Algebra linear exata sobre Q.
# ---------------------------------------------------------------------------

def matmul(A, Bm):
    n, m, p = len(A), len(Bm), len(Bm[0])
    return [[sum((A[i][k] * Bm[k][j] for k in range(m)), F(0)) for j in range(p)]
            for i in range(n)]


def transpose(A):
    return [list(col) for col in zip(*A)]


def frobenius2(A) -> F:
    return sum((x * x for row in A for x in row), F(0))


def ldlt_exata(A):
    """Fatoracao A = L D L^T exata sobre Q para A simetrica com pivots != 0.

    Retorna (L, D) com L triangular inferior unitaria, D diagonal.
    Levanta ArithmeticError se algum pivot for zero (matriz indefinida
    singular ou nao fatoravel sem permutacao).
    """
    n = len(A)
    L = [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    D = [F(0)] * n
    for j in range(n):
        d = A[j][j] - sum((L[j][k] * L[j][k] * D[k] for k in range(j)), F(0))
        if d == 0:
            raise ArithmeticError("pivot nulo em LDL^T (linha %d)" % j)
        D[j] = d
        for i in range(j + 1, n):
            lij = (A[i][j] - sum((L[i][k] * L[j][k] * D[k] for k in range(j)), F(0))) / d
            L[i][j] = lij
    return L, D


def inversa_exata(A):
    """Inversa exata sobre Q por eliminacao de Gauss-Jordan com fracoes."""
    n = len(A)
    M = [A[i][:] + [F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        if M[p][c] == 0:
            raise ArithmeticError("matriz singular (coluna %d)" % c)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]


def piso_ldlt_racional(A):
    """Certificado racional exato de piso espectral (Teorema V129-T4.1):

    Com A = L D L^T exata (LDL^T sobre Q) e c = ||L^{-1}||_F^2:
        lambda_min(A) >= (min_i d_i) / c.
    Retorna (piso, min_d, c) como Fraction; levanta erro se algum pivot <= 0
    (nesse caso nao ha certificado de positiveza por esta rota).
    """
    L, D = ldlt_exata(A)
    if min(D) <= 0:
        raise ArithmeticError("pivo nao positivo: sem certificado de positivo-definicao")
    Linv = inversa_exata(L)
    c = frobenius2(Linv)
    return min(D) / c, min(D), c


def piso_gershgorin_intervalo(lo, hi):
    """Piso de Gershgorin para familia intervalar: entrada (lo[i][j], hi[i][j]).

    lambda_min(M) >= min_i ( lo_ii - sum_{j != i} max(|lo_ij|, |hi_ij|) ).
    Exato em aritmetica racional para toda a familia de matrizes simetricas
    com entradas nos intervalos.
    """
    n = len(lo)
    pisos = []
    for i in range(n):
        soma = sum((max(abs(lo[i][j]), abs(hi[i][j])) for j in range(n) if j != i), F(0))
        pisos.append(lo[i][i] - soma)
    return min(pisos)


# ---------------------------------------------------------------------------
# Lema do piso em blocos (quantidades racionais).
# ---------------------------------------------------------------------------

def piso_bloco2(lambda_A: F, lambda_D: F, norma_C: F) -> F:
    """Lema V129-T5.1: para M = [[A,C],[C^T,D]] simetrica,
    lambda_min(M) >= min(lambda_min(A), lambda_min(D)) - ||C||_2.
    Aqui apenas a combinacao racional (a prova e analitica no relatorio)."""
    return min(lambda_A, lambda_D) - norma_C


# ---------------------------------------------------------------------------
# Utilidades de E/S exata.
# ---------------------------------------------------------------------------

def frac_str(x: F) -> str:
    return str(x.numerator) + "/" + str(x.denominator)


def log10_frac_acima(x: F, prec: int = 6) -> float:
    """log10 de uma fracao positiva, apenas para EXIBICAO (nunca para certificar)."""
    assert x > 0
    num, den = x.numerator, x.denominator
    import math
    return math.log10(num) - math.log10(den)


def json_fracao(x: F):
    return {"num": str(x.numerator), "den": str(x.denominator),
            "aprox": repr(float(x)) if x != 0 else "0.0"}
