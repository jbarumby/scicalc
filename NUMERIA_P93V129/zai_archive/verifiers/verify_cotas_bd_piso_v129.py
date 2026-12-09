"""NUMERIA P93-V129 -- Objetivos 2 e 3: cotas de perturbacao de B,D apos o
precondicionamento historico R e preservacao do piso conjunto 23/8192.

Modelos de propagacao (Proposicao V129-P4.2, estruturas documentadas em
V96/V97/V120): a forma conjunta precondicionada tem estrutura de blocos
[[A, C],[C^T, D]] com C = R^T B nas direcoes de momento (fator R de um lado)
e D sem fator. A V127 usa implicitamente este modelo; registramos tambem o
modelo conservativo de dois lados. Caps autenticados: ||R||_F < 10^57 e
||R||_F^2 < 10^114 (verify_skip.py, ambas as paridades).

  M1 (um lado, documentado):    ||Delta C|| <= 10^57  * ||Delta B||_F,
                                ||Delta D|| <=           ||Delta D||_F
  M2 (dois lados, conservativo): ||Delta C|| <= 10^114 * ||Delta B||_F,
                                ||Delta D|| <= 10^114 * ||Delta D||_F

Lema do piso em blocos (Teorema V129-T5.1): para M = [[A,C],[C^T,D]] simetrica,
    lambda_min(M) >= min(lambda_min(A), lambda_min(D)) - ||C||_2.
Consequencia da preservacao (Teorema V129-T5.2): se o certificado condicional
da V120/V121 da lambda_min >= 23/8192 + sigma (sigma = folga certificada),
entao apos TODAS as substituicoes V129:
    lambda_min' >= 23/8192 + sigma - eta_total,
    eta_total = max(||Delta A||, ||Delta D||) + ||Delta C||,
e o piso 23/8192 permanece valido se eta_total <= sigma (comparacao exata).

Componentes do eta_total (tudo exato):
  eta_skip   : orcamento de omisso dos 78 paineis (modelos M1/M2, com
               r_Taylor V127 e r_ext V129 em T=240 e T=698);
  eta_bridge : ponte beta (kappa^B, kappa^D por banda x rho_beta);
  eta_width  : larguras intervalares dos blocos V128.

Certificados exatos demonstrados (EXEMPLAR, maquinaria):
  (E1) piso por LDL^T exata sobre Q: lambda_min >= min(d_i)/||L^{-1}||_F^2
       (Teorema V129-T4.1) em matriz racional 50x50 e 12x12;
  (E2) sigma_min(R)^2 >= 1/||R^{-1}||_F^2 em R racional;
  (E3) orcamento de preservacao de dois lados:
       eta_B <= lambda_min^LB - (23/8192)*||R^{-1}||_F^2.
  (R1) piso intervalar REAL do bloco D_nodal do painel 0 (144 entradas de
       blocks_bd.json autenticado): demonststra dominacao nula.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from lib_racional_v129 import (B_BUDGET_V127, D_BUDGET_V127, FLOOR_TARGET,
                               N_TAIL_START, PRECOND_BUDGET_V127, R_FROB2_CAP,
                               R_FROB_CAP, WIDTH_CAP_V128, duplo_fatorial_impar,
                               frac_str, frobenius2, inversa_exata,
                               piso_bloco2, piso_gershgorin_intervalo,
                               piso_ldlt_racional, r_taylor_v127, sqrt_racional_lower,
                               sqrt_racional_upper)
from math import factorial
import extrair_v129
from verify_extensao_eliminacao_v129 import r_ext_x_exato, log10f


def lambda_min_intervalo_2x2(lo, hi):
    """Piso exato de lambda_min para matriz 2x2 com entradas em [lo,hi] (pares)."""
    return piso_gershgorin_intervalo(lo, hi)


def exemplar_ldlt(n: int, semente: int, mu: F):
    """Matriz racional SPD M = G^T G + mu*I com G racional (EXEMPLAR)."""
    import random
    rng = random.Random(semente)
    G = [[F(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(n)] for _ in range(n)]
    Gt = [list(c) for c in zip(*G)]
    M = [[sum((Gt[i][k] * G[k][j] for k in range(n)), F(0)) for j in range(n)] for i in range(n)]
    for i in range(n):
        M[i][i] += mu
    return M


def run(pkg: Path, bd: Path) -> dict:
    dados = extrair_v129.carregar(pkg, bd)
    a = dados["a"]

    # ---------------- orcamentos de omisso (skip) ----------------------------
    r240T = r_taylor_v127(F(240))
    b127 = 44 * F(240) * r240T
    d127 = 22 * F(240) * r240T * r240T
    e240 = r_ext_x_exato(a * F(240))
    rext240 = e240["r_ext"]
    bext240 = 44 * F(240) * rext240
    dext240 = 22 * F(240) * rext240 * rext240
    Tstar = 401  # T*_{22} certificado pelo verificador da extensao
    eTs = r_ext_x_exato(a * F(Tstar))
    rextTs = eTs["r_ext"]
    bextTs = 44 * F(Tstar) * rextTs
    dextTs = 22 * F(Tstar) * rextTs * rextTs

    def orc(b, d):
        return {"log10_B": round(log10f(b), 2), "log10_D": round(log10f(d), 2),
                "M1_precond_1e-22": R_FROB_CAP * b + d < PRECOND_BUDGET_V127,
                "M2_precond_1e-22": R_FROB2_CAP * (b + d) < PRECOND_BUDGET_V127,
                "M1_valor": frac_str(R_FROB_CAP * b + d),
                "M2_valor": frac_str(R_FROB2_CAP * (b + d))}

    skip = {
        "V127_T240_rTaylor": orc(b127, d127),
        "V129_T240_rExt": orc(bext240, dext240),
        "V129_T401_rExt": orc(bextTs, dextTs),
    }

    # ---------------- ponte beta (Objetivo 1, resumo) ------------------------
    from verify_ponte_beta_v129 import caps_propagacao, orcamentos_banda
    U = dados["U_cap"]
    J2 = max(dados["J_frob2_por_paridade"].values())
    caps = caps_propagacao(a, J2, U)
    kbs = orcamentos_banda(caps, U)
    kB_max = max(F(v["kappa_B"]) for v in kbs.values())
    kD_max = max(F(v["kappa_D"]) for v in kbs.values())
    rho_gate = F(1, 2 ** 650)      # gate V124 (max beta), exato
    rho_exemplo = F(1, 2 ** 200)   # cenario conservador de exemplo
    eta_bridge_gate = kB_max * rho_gate + kD_max * rho_gate * F(0) \
        + (R_FROB_CAP * kB_max + kD_max) * rho_gate
    eta_bridge_gate_M2 = (R_FROB2_CAP * (kB_max + kD_max)) * rho_gate
    eta_bridge_ex = (R_FROB_CAP * kB_max + kD_max) * rho_exemplo

    # ---------------- larguras V128 ------------------------------------------
    wB = sqrt_racional_upper(612 * 50) * WIDTH_CAP_V128
    wD = sqrt_racional_upper(50 * 50) * WIDTH_CAP_V128
    eta_width = {"B_F": frac_str(wB), "D_F": frac_str(wD),
                 "M1_C_1lado": frac_str(R_FROB_CAP * wB),
                 "M2_2lados": frac_str(R_FROB2_CAP * (wB + wD))}

    # ---------------- (E1) certificados LDL^T EXEMPLAR -----------------------
    def cert_ldlt(n, semente, mu):
        M = exemplar_ldlt(n, semente, mu)
        piso, min_d, c = piso_ldlt_racional(M)
        # Checagem de regressao (condicao necessaria do certificado): para
        # vetores racionais aleatorios x, x^T M x >= piso * ||x||^2 deve valer;
        # uma violacao provaria o certificado falso.
        import random as _r
        rng2 = _r.Random(semente * 31 + 7)
        viola = 0
        for _ in range(200):
            x = [F(rng2.randint(-9, 9), rng2.randint(1, 7)) for _ in range(n)]
            xMx = sum((x[i] * sum((M[i][k] * x[k] for k in range(n)), F(0))
                       for i in range(n)), F(0))
            nx2 = sum((v * v for v in x), F(0))
            if xMx < piso * nx2:
                viola += 1
        return {"n": n, "mu_construcao": frac_str(mu),
                "min_d": frac_str(min_d), "frob2_Linv": frac_str(c),
                "piso_certificado": frac_str(piso),
                "violacoes_200_vetores": viola,
                "regressao_ok": viola == 0,
                "piso_maior_23_8192": piso > FLOOR_TARGET}

    E1 = [cert_ldlt(12, 1, F(23, 8192) + F(1, 100)),
          cert_ldlt(50, 2, F(23, 8192) + F(1, 100))]

    # ---------------- (E2) sigma_min^2 >= 1/||R^{-1}||_F^2 EXEMPLAR ----------
    import random
    rng = random.Random(7)
    R = [[F(rng.randint(-5, 5), rng.randint(1, 9)) for _ in range(12)] for _ in range(12)]
    Rinv = inversa_exata(R)
    sig2_lb = 1 / frobenius2(Rinv)
    E2 = {"n": 12, "frob2_R": frac_str(frobenius2(R)),
          "frob2_Rinv": frac_str(frobenius2(Rinv)),
          "sigma_min2_cota_inferior": frac_str(sig2_lb),
          "desigualdade_sigma_min2_le_frob2_R": sig2_lb <= frobenius2(R)}

    # ---------------- (E3) orcamento de preservacao dois lados ---------------
    M = exemplar_ldlt(50, 3, F(1, 4))
    piso_M, min_d_M, c_M = piso_ldlt_racional(M)
    Rinv_frob2 = frobenius2(inversa_exata(R))
    orcamento_preserv = piso_M - FLOOR_TARGET * Rinv_frob2
    E3 = {"lambda_min_LB_50x50": frac_str(piso_M),
          "frob2_Rinv": frac_str(Rinv_frob2),
          "orcamento_eta_B_preservacao": frac_str(orcamento_preserv),
          "formula": "eta_B <= lambda_min^LB - (23/8192)*||R^{-1}||_F^2"}

    # ---------------- (R1) piso intervalar REAL: D_panel0 e B_0 --------------
    # Dados autenticados de blocks_bd.json (painel 0). Conforme o relatorio
    # V126: os blocos D_0 (50x50) e B_0 (144x12) sao rigorosamente dominados
    # pelos pisos (regiao evanescente profunda: j_1200(a*t) com a*t <= 0.39).
    bd_json = json.loads((bd / "NUMERIA_P93V126_BLOCKS_BD.json").read_text())
    S768 = 1 << 768

    def piso_d0(p):
        up = bd_json["blocks"]["D_panel0"][str(p)]["upper"]
        m = len(up)
        lo = [[F(0)] * m for _ in range(m)]
        hi = [[F(0)] * m for _ in range(m)]
        for i, row in enumerate(up):
            for k, par in enumerate(row):
                j = i + k
                l_, u_ = int(par[0]), int(par[1])
                lo[i][j] = lo[j][i] = F(l_, S768)
                hi[i][j] = hi[j][i] = F(u_, S768)
        piso = piso_gershgorin_intervalo(lo, hi)
        maior_abs = max(max(abs(lo[i][j]), abs(hi[i][j])) for i in range(m) for j in range(m))
        return {"paridade": p, "dim": m,
                "piso_gershgorin_intervalar": frac_str(piso),
                "maior_abs_entrada": frac_str(maior_abs),
                "dominado_pelo_piso_23_8192": maior_abs < FLOOR_TARGET / 10 ** 40}

    def largura_b0(p):
        tab = bd_json["blocks"]["B_panel0"][str(p)]["table"]
        lmax = max(F(int(x[1]) - int(x[0]), S768) for row in tab for x in row)
        contendo_zero = all(int(x[0]) <= 0 <= int(x[1]) for row in tab for x in row)
        return {"paridade": p, "shape": bd_json["blocks"]["B_panel0"][str(p)]["shape"],
                "largura_maxima": frac_str(lmax),
                "todos_recintos_contem_zero": contendo_zero}

    R1 = {"D_panel0": [piso_d0(0), piso_d0(1)],
          "B_panel0": [largura_b0(0), largura_b0(1)],
          "fonte": "blocks_bd.json SHA 3ed46bca...20670 (autenticado V127)"}

    # ---------------- piso conjunto: livro-razao -----------------------------
    # sigma (folga) e parametro do certificado condicional V120/V121
    # [BLOQUEADO-ARTEFATO]; cenarios de exemplo para leitura.
    eta_total_M1 = R_FROB_CAP * b127 + d127          # V127 original
    eta_total_M1_ref = R_FROB_CAP * bext240 + dext240
    eta_total_M2_ref = R_FROB2_CAP * (bext240 + dext240)
    eta_total_M2_698 = R_FROB2_CAP * (bextTs + dextTs)
    cenarios_sigma = {}
    for nome, eta in [("V127_M1_T240", eta_total_M1),
                      ("V129_M1_T240", eta_total_M1_ref),
                      ("V129_M2_T240", eta_total_M2_ref),
                      ("V129_M2_T401", eta_total_M2_698),
                      ("ponte_gate_M1", eta_bridge_gate),
                      ("ponte_gate_M2", eta_bridge_gate_M2),
                      ("ponte_exemplo_2^-200_M1", eta_bridge_ex)]:
        sigma_min = eta
        cenarios_sigma[nome] = {
            "log10_eta": round(log10f(eta), 2) if eta > 0 else None,
            "sigma_minimo_exigido": frac_str(sigma_min),
            "23_8192": frac_str(FLOOR_TARGET)}

    return {
        "schema": "NUMERIA.P93V129.COTAS_BD_PISO.1",
        "orcamentos_skip": skip,
        "ponte": {"kappa_B_max": frac_str(kB_max), "kappa_D_max": frac_str(kD_max),
                  "rho_gate_2^-650": frac_str(rho_gate),
                  "rho_exemplo_2^-200": frac_str(rho_exemplo),
                  "eta_bridge_gate_M1": frac_str(eta_bridge_gate),
                  "eta_bridge_gate_M2": frac_str(eta_bridge_gate_M2),
                  "eta_bridge_exemplo_M1": frac_str(eta_bridge_ex)},
        "larguras_v128": eta_width,
        "certificados_EXEMPLAR": {"E1_ldlt": E1, "E2_sigma_min": E2, "E3_orcamento": E3},
        "R1_piso_intervalar_D_nodal_painel0_REAL": R1,
        "piso_conjunto": {"piso_alvo": frac_str(FLOOR_TARGET),
                          "cenarios_sigma": cenarios_sigma,
                          "nota": "sigma e a folga do certificado condicional V120/V121 "
                                  "[BLOQUEADO-ARTEFATO]; os cenarios quantificam o sigma_minimo "
                                  "exigido por cada modelo de propagacao"},
        "premissas": ["H-V120: ||R||_F^2 < 10^114, ambas paridades (verify_skip V127)",
                      "H-STRUCT: forma conjunta [[A,C],[C^T,D]] com C = R^T B (V96/V97)",
                      "H-FLOOR: certificado condicional lambda_min >= 23/8192 + sigma",
                      "E1-E3 sao EXEMPLARES da maquinaria, nao os blocos reais"],
        "flags": {"head650_release": False, "crossing_certified": False,
                  "RH_certified": False},
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg", type=Path, default=Path("/home/z/my-project/work_v126/package"))
    ap.add_argument("--bd", type=Path, default=Path("/home/z/my-project/download"))
    ap.add_argument("--out", type=Path,
                    default=Path(__file__).parent.parent / "results" / "cotas_bd_piso_v129.json")
    args = ap.parse_args()
    res = run(args.pkg, args.bd)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    sk = res["orcamentos_skip"]
    print("skip V127  T240 rTaylor: M1<1e-22:", sk["V127_T240_rTaylor"]["M1_precond_1e-22"],
          "| M2<1e-22:", sk["V127_T240_rTaylor"]["M2_precond_1e-22"])
    print("skip V129  T240 rExt   : M1<1e-22:", sk["V129_T240_rExt"]["M1_precond_1e-22"],
          "| M2<1e-22:", sk["V129_T240_rExt"]["M2_precond_1e-22"])
    print("skip V129  T401 rExt   : M1<1e-22:", sk["V129_T401_rExt"]["M1_precond_1e-22"],
          "| M2<1e-22:", sk["V129_T401_rExt"]["M2_precond_1e-22"])
    print("E1 ldlt regressao:", [c["regressao_ok"] for c in res["certificados_EXEMPLAR"]["E1_ldlt"]],
          "| pisos > 23/8192:", [c["piso_maior_23_8192"] for c in res["certificados_EXEMPLAR"]["E1_ldlt"]])
    print("E2 sigma_min^2 <= ||R||_F^2:", res["certificados_EXEMPLAR"]["E2_sigma_min"]["desigualdade_sigma_min2_le_frob2_R"])
    print("R1 D_panel0 dominado:", [x["dominado_pelo_piso_23_8192"] for x in res["R1_piso_intervalar_D_nodal_painel0_REAL"]["D_panel0"]])
    print("-> ", args.out)
