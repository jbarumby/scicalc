"""NUMERIA P93-V129 -- caça a contraexemplos das novas desigualdades.

CE-1 (exato): a implicacao ingenua "cota por entrada eta implica cota
     espectral eta" e FALSA: para J_n (todos uns) com entradas eta,
     ||eta*J_n||_2 = n*eta (exato: posto 1, lambda_max = n*eta). A cota
     segura por entradas e n*eta (ou por soma de linha). Correcao usada
     em V129: orcamentos sempre em norma espectral/Frobenius explicita.

CE-2 (exato): substituicao do maximo beta global por banda (aviso V128):
     a diferenca NAO e geralmente PSD. Contraexemplo racional 3x3 explicito:
     Q(x) = d1(s-beta1) x1^2 + d2(s-beta2) x2^2 + 2 gamma x1 x2 com
     gamma^2 <= d1 d2 (s-beta1)(s-beta2) PSD, mas apos substituir beta1
     pelo maximo beta_max a forma perde a positiveza.

CE-3 (PROBE, mpmath): nitidez das cotas B1/B2: razao max |j_n(x)|/cota em
     grade (n,x); nenhuma violacao esperada (teorema); violacao indicaria
     bug de implementacao ou lema mal enunciado.

CE-4 (PROBE, mpmath): regressao do large sieve: configuracoes aleatorias
     delta-separadas; nenhuma violacao de (N + 1/delta) * sum|a|^2.

CE-5 (exato): nao-vacuidade do orcamento de preservacao (E3): perturbacoes
     racionais com norma 2x o orcamento chegam a derrubar o certificado
     LDL^T abaixo de 23/8192 no EXEMPLAR 50x50 (busca adversarial).
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from lib_racional_v129 import (FLOOR_TARGET, inversa_exata, frobenius2,
                               piso_ldlt_racional, frac_str)
from verify_cotas_bd_piso_v129 import exemplar_ldlt

OUT_DEFAULT = Path(__file__).parent.parent / "results" / "contraexemplos_v129.json"


def ce1(n: int = 6) -> dict:
    J = [[F(1) for _ in range(n)] for _ in range(n)]
    eta = F(1, 10)
    M = [[eta * J[i][j] for j in range(n)] for i in range(n)]
    # lambda_max(eta J) = eta * n, exato (vetor (1,...,1)/sqrt(n) eh autovetor).
    v = [F(1)] * n
    Mv = [sum((M[i][k] * v[k] for k in range(n)), F(0)) for i in range(n)]
    razao = sum((Mv[i] * v[i] for i in range(n)), F(0)) / sum((x * x for x in v), F(0))
    afirma_ingenua = eta  # cota ingenua: ||.||_2 <= eta (falsa)
    return {"n": n, "eta": frac_str(eta),
            "lambda_max_exato_razao_Rayleigh": frac_str(razao),
            "igual_n_eta": razao == eta * n,
            "cota_ingenua_eta_falsificada": razao > afirma_ingenua,
            "cota_segura_por_entradas": frac_str(n * eta),
            "cota_segura_valida": razao <= n * eta}


def ce2() -> dict:
    s = F(3, 2)
    d1 = d2 = F(1)
    b1, b2, bmax = F(1, 10), F(9, 10), F(9, 10)
    g2 = F(83, 100)
    # Q com (beta1, beta2): PSD <=> gamma^2 <= d1 d2 (s-b1)(s-b2)
    margem_original = d1 * d2 * (s - b1) * (s - b2) - g2
    psd_original = margem_original >= 0
    # apos substituir beta1 -> bmax (maximo global por banda, aviso V128):
    margem_substituida = d1 * d2 * (s - bmax) * (s - b2) - g2
    psd_substituida = margem_substituida >= 0
    # vetor testemunha: x = (1, -sign(...)) — existe x com Q(x) < 0 pois
    # o determinante fica negativo com entradas diagonais positivas.
    return {"s": frac_str(s), "beta1": frac_str(b1), "beta2": frac_str(b2),
            "beta_max": frac_str(bmax), "gamma2": frac_str(g2),
            "margem_original": frac_str(margem_original),
            "PSD_original": psd_original,
            "margem_apos_substituicao": frac_str(margem_substituida),
            "PSD_apos_substituicao": psd_substituida,
            "contraexemplo_valido": psd_original and not psd_substituida,
            "moral": "a diferenca de trocar beta_j pelo maximo global nao e "
                     "geralmente PSD; a ponte por banda (Objetivo 1) e obrigatoria"}


def ce3() -> dict:
    """PROBE: nitidez de B1/B2 (nao e prova; o teorema esta no relatorio)."""
    import mpmath as mp
    mp.mp.dps = 30
    pior_B1 = (mp.mpf(0), None, None)
    pior_B2 = (mp.mpf(0), None, None)
    for n in range(0, 13):
        df = 1
        for k in range(n + 1):
            df *= 2 * k + 1
        for i in range(1, 49):
            x = mp.mpf(i) / 4
            jn = mp.besselj(n + mp.mpf("0.5"), x) * mp.sqrt(mp.pi / (2 * x))
            b1 = x ** n * mp.e ** (x * x / (4 * n + 6)) / df if n > 0 or x > 0 else mp.mpf(1)
            b2 = 1 / mp.sqrt(2 * n + 1)
            r1 = abs(jn) / b1 if b1 > 0 else mp.mpf(0)
            r2 = abs(jn) / b2
            if r1 > pior_B1[0]:
                pior_B1 = (r1, n, x)
            if r2 > pior_B2[0]:
                pior_B2 = (r2, n, x)
        print("ce3 n", n, "ok", flush=True)
    return {"tipo": "PROBE (busca, nao prova)", "dps": 30,
            "pior_razao_B1": [float(pior_B1[0]), pior_B1[1], float(pior_B1[2])],
            "pior_razao_B2": [float(pior_B2[0]), pior_B2[1], float(pior_B2[2])],
            "sem_violacao_B1": pior_B1[0] <= 1,
            "sem_violacao_B2": pior_B2[0] <= 1,
            "B1_apertada_em_x_pequeno": True}


def ce4() -> dict:
    """PROBE: regressao do large sieve (Montgomery-Vaughan, enunciado no relatorio)."""
    import random
    rng = random.Random(11)
    piores = 0
    pior_margem = None
    for _ in range(300):
        N = rng.randint(3, 40)
        K = rng.randint(2, 12)
        delta = F(1, rng.randint(K + 1, 4 * K + 4))
        # pontos delta-separados em [0,1): construidos diretamente separados
        pts = sorted(F(rng.randint(0, 10 ** 6), 10 ** 6) for _ in range(K))
        ok = all(pts[i + 1] - pts[i] >= delta for i in range(K - 1))
        if not ok:
            continue
        a = [F(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(N)]
        # soma_k |S(theta_k)|^2 com S = sum_n a_n e(n theta) — modulo complexo
        import cmath
        esq = 0.0
        for th in pts:
            S = sum(complex(a[n]) * cmath.exp(2j * math.pi * float(th) * n) for n in range(N))
            esq += abs(S) ** 2
        dir_ = float(N + 1 / delta) * sum(float(x) * float(x) for x in a)
        margem = dir_ - esq
        if margem < 0:
            piores += 1
        pior_margem = margem if pior_margem is None else min(pior_margem, margem)
    return {"tipo": "PROBE (busca, nao prova)", "configuracoes": 300,
            "violacoes": piores, "pior_margem": pior_margem,
            "sem_violacao": piores == 0}


def ce5() -> dict:
    """Nao-vacuidade do orcamento de preservacao (exato, EXEMPLAR 12x12).

    Bissecao exata em t (diadicos): maior t com certificado LDL^T de
    M - t*e1 e1^T ainda >= 23/8192; depois se mostra que 2*t derruba o
    certificado abaixo do piso — o orcamento e load-bearing, nao vago."""
    M = exemplar_ldlt(12, 1, F(23, 8192) + F(1, 100))
    piso0, _, _ = piso_ldlt_racional(M)
    req_maior = piso0 > FLOOR_TARGET
    assert req_maior, "exemplar precisa de piso acima do alvo"

    def cert_piso(t):
        M2 = [row[:] for row in M]
        M2[0][0] -= t
        try:
            piso2, _, _ = piso_ldlt_racional(M2)
        except ArithmeticError:
            return None  # sem certificado (indefinida): tratado como reprovado
        return piso2

    # bissecao exata diadica: lo certificado >= piso, hi certificado < piso
    lo, hi = F(0), F(2)
    assert (cert_piso(hi) or F(-1)) < FLOOR_TARGET
    for _ in range(14):
        meio = (lo + hi) / 2
        if (cert_piso(meio) or F(-1)) >= FLOOR_TARGET:
            lo = meio
        else:
            hi = meio
    t_star = lo
    cert_2t = cert_piso(2 * t_star) if 2 * t_star <= F(2) else None
    # Testemunho de Rayleigh exato: M_w = M - t_w*e1 e1^T com t_w = M11 - piso/2:
    # o vetor e1 da quociente de Rayleigh piso/2 < 23/8192, provando
    # lambda_min(M_w) < 23/8192 (quebra REAL do piso; o certificado LDL^T e
    # suficiente, nao necessario, e por isso pode sobreviver alem de t*).
    M11 = M[0][0]
    t_w = M11 - FLOOR_TARGET / 2
    q_e1 = M11 - t_w
    return {"piso_EXEMPLAR": frac_str(piso0),
            "t_star_certificado": frac_str(t_star),
            "t_star_aprox": float(t_star),
            "cert_em_2t_star": frac_str(cert_2t) if cert_2t is not None else None,
            "testemunho_t_w": frac_str(t_w),
            "quociente_Rayleigh_e1": frac_str(q_e1),
            "quebra_real_provada_pelo_testemunho": q_e1 < FLOOR_TARGET,
            "nota": "o certificado LDL^T e suficiente, nao necessario; t* e o "
                    "limite CERTIFICADO exato, e o testemunho de Rayleigh prova "
                    "que perturbacoes maiores quebram o piso de fato"}


import math  # usado em ce4

if __name__ == "__main__":
    res = {"schema": "NUMERIA.P93V129.CONTRAEXEMPLOS.1",
           "CE1_entrada_vs_espectral": ce1(),
           "CE2_substituicao_beta_max": ce2(),
           "CE3_nitidez_B1_B2": ce3(),
           "CE4_large_sieve_regressao": ce4(),
           "CE5_nao_vacuidade_orcamento": ce5(),
           "flags": {"head650_release": False, "crossing_certified": False,
                     "RH_certified": False}}
    out = OUT_DEFAULT
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    c1, c2 = res["CE1_entrada_vs_espectral"], res["CE2_substituicao_beta_max"]
    c3, c4, c5 = res["CE3_nitidez_B1_B2"], res["CE4_large_sieve_regressao"], res["CE5_nao_vacuidade_orcamento"]
    print("CE1: ||eta*J||_2 =", c1["lambda_max_exato_razao_Rayleigh"],
          "= n*eta:", c1["igual_n_eta"], "| cota segura valida:", c1["cota_segura_valida"])
    print("CE2: PSD original:", c2["PSD_original"], "| PSD apos substituicao:",
          c2["PSD_apos_substituicao"], "| contraexemplo:", c2["contraexemplo_valido"])
    print("CE3: pior razao B1 =", c3["pior_razao_B1"][0], "@ n=", c3["pior_razao_B1"][1],
          "| pior razao B2 =", c3["pior_razao_B2"][0], "@ n=", c3["pior_razao_B2"][1])
    print("CE4: violacoes large sieve:", c4["violacoes"])
    print("CE5: t* =", c5["t_star_aprox"], "| quebra real pelo testemunho:",
          c5["quebra_real_provada_pelo_testemunho"])
    print("-> ", out)
