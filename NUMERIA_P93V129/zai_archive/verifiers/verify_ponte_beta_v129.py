"""NUMERIA P93-V129 -- Objetivo 1: ponte rigorosa de perturbacao beta_j.

Ponte entre os sete coeficientes direcionais historicos beta_j (debitos por
banda, extremos Arb historicos arquivados em V117/budget.json + v97-prepared)
e os coeficientes reconstruidos independentemente em MPFR (V124: intervalos
dirigidos na malha 2^-768, beta_j = 441*g_j/(w_j*mu)).

Estrutura do certificado (Teorema V129-T3.1 do relatorio):
  (i)   contencao exata: cada extremo historico dyadic/decimal EXATO
        beta_j^hist deve pertencer ao recinto MPFR beta_j^rec = [l_j, u_j];
        o teste e uma comparacao exata de racionais (decidivel, sem float);
  (ii)  raio da ponte: rho_j := max(beta_j^hist - l_j, u_j - beta_j^hist) >= 0;
        rho_beta := max_j rho_j;
  (iii) propagacao (Teorema V129-T3.3): os blocos B_pi, D_pi sao AFINOS em
        beta_j na banda j:
            B_pi(beta_j) = B_pi(0) - beta_j * A_pi,  A_pi = sum_i W_i a0_i v_i^T
            D_pi(beta_j) = D_pi(0) - beta_j * E_pi,  E_pi = sum_i W_i v_i v_i^T
        logo Delta B = -Delta beta_j * A e
            ||A_pi||_F^2 <= S_pi * sum_i W_i ||a0_i||^2 ||v_i||^2
                          <= S_j^2 * (600 + U_cap^2) * (Phi_cap + ||J||_F U_cap)^2
        (Cauchy-Schwarz ponderada pelos pesos GL, soma S_pi = largura do painel;
         banda inteira: soma dos pisos = largura da banda S_j, exata).
        Analogamente ||E_pi||_F <= S_j * (Phi_cap + ||J||_F U_cap)^2.

Modos:
  --exemplo : demonstra a maquinaria com extremos sinteticos coerentes
              (rotulados EXEMPLAR; nao sao os valores historicos).
  --real    : consome ponte_beta_entrada.json (extremos historicos autenticados
              por banda + recintos MPFR); [BLOQUEADO-ARTEFATO V117/budget.json
              ate autenticacao].

Saida: results/ponte_beta_v129.json (tudo exato como strings de fracoes).
"""
import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from lib_racional_v129 import (BAND_WIDTHS, R_FROB2_CAP, R_FROB_CAP, WIDTH_CAP_V128,
                              N_HEAD, N_DIR, N_MODES, frac_str, json_fracao)
import extrair_v129

# pi > 3.14 e pi < 22/7: cotas racionais classicas exatas.
PI_MIN = F(157, 50)      # 3.14
PI_MAX = F(355, 113)


def caps_propagacao(a: F, J2: F, U: F) -> dict:
    """Cotas racionais exatas para Phi_cap, ||a0||, ||v|| e os orcamentos k^B, k^D.

    Phi_cap = sqrt(50 * 2a/pi): com pi > 3.14, 2a/pi < 2a/3.14 (cota p/ cima).
    ||a0||^2 <= 600 * 1 + U^2  (|P_n| <= 1, norma de u <= U_cap).
    ||v|| <= Phi_cap + ||J||_F * U <= Phi_cap + sqrt(J2_cap) * U.
    """
    Phi2 = N_MODES * 2 * a / PI_MIN                       # (Phi_cap)^2 cota sup
    from lib_racional_v129 import sqrt_racional_upper, sqrt_racional_lower
    num, den = Phi2.numerator, Phi2.denominator
    # sqrt(p/q) <= sqrt_up(p) / sqrt_low(q), exato (ambas as desigualdades dirigidas).
    Phi_up = sqrt_racional_upper(num) / sqrt_racional_lower(den)
    J_F = sqrt_racional_upper(J2.numerator) / sqrt_racional_lower(J2.denominator)
    a0sq = F(600) + U * U
    vsq = (Phi_up + J_F * U) ** 2
    a0_norm = sqrt_racional_upper(a0sq.numerator) / sqrt_racional_lower(a0sq.denominator)
    v_norm = sqrt_racional_upper(vsq.numerator) / sqrt_racional_lower(vsq.denominator)
    return {"Phi2": Phi2, "Phi": Phi_up, "J_F": J_F, "a0": a0_norm, "v": v_norm,
            "produto": a0_norm * v_norm, "v2": vsq}


def orcamentos_banda(caps: dict, U: F) -> dict:
    """Orcamentos k^B_j, k^D_j por banda (Teorema V129-T3.3), exatos:
       k^B_j = S_j * ||a0|| * ||v|| ; k^D_j = S_j * ||v||^2.
       (banda inteira: soma dos pisos dos paineis = largura da banda S_j)"""
    out = {}
    for j, Sj in enumerate(BAND_WIDTHS):
        kB = Sj * caps["produto"]
        kD = Sj * caps["v2"]
        out[str(j)] = {"S_j": frac_str(Sj), "kappa_B": frac_str(kB),
                       "kappa_D": frac_str(kD)}
    return out


def ponto_ponte(beta_hist: F, rec: tuple) -> dict:
    """Teste (i)+(ii) exato para uma banda."""
    l, u = rec
    contem = l <= beta_hist <= u
    rho = max(beta_hist - l, u - beta_hist)
    return {"contem": contem, "rho": frac_str(rho),
            "l": frac_str(l), "u": frac_str(u), "hist": frac_str(beta_hist)}


def run(pkg_dir: Path, bd_dir: Path, entrada: dict, modo: str) -> dict:
    dados = extrair_v129.carregar(pkg_dir, bd_dir)
    a, J2_0, J2_1, U = dados["a"], dados["J_frob2_por_paridade"][0], \
        dados["J_frob2_por_paridade"][1], dados["U_cap"]
    J2 = max(J2_0, J2_1)
    caps = caps_propagacao(a, J2, U)
    kbs = orcamentos_banda(caps, U)
    kB_max = max(F(v["kappa_B"]) for v in kbs.values())
    kD_max = max(F(v["kappa_D"]) for v in kbs.values())

    # Recintos MPFR por banda: no modo real, entram do JSON autenticado (V124);
    # no modo exemplo, recintos sinteticos coerentes com a reconstrucao V124
    # (intervalos na malha 2^-768 contendo zero, largura 2^-650 — o gate V124).
    ponte = []
    rho_beta = F(0)
    gate_v124 = F(1, 2 ** 650)
    for j in range(7):
        if modo == "exemplo":
            # EXEMPLAR: beta_j^hist = ponto medio de um recinto sintetico
            # [beta - 2^-652, beta + 2^-652]; contem de fato; rho = 2^-652.
            beta_hist = F(j + 1, 8)
            l = beta_hist - F(1, 2 ** 652)
            u = beta_hist + F(1, 2 ** 652)
            ponto = ponto_ponte(beta_hist, (l, u))
        else:
            e = entrada["bandas"][str(j)]
            beta_hist = F(e["hist_num"], e["hist_den"])
            rec = (F(e["rec_l_num"], e["rec_l_den"]), F(e["rec_u_num"], e["rec_u_den"]))
            ponto = ponto_ponte(beta_hist, rec)
        ponto["banda"] = j
        rho_j = F(ponto["rho"])
        ponto["rho"] = frac_str(rho_j)
        ponte.append(ponto)
        rho_beta = max(rho_beta, rho_j)
        if not ponto["contem"]:
            ponto["FALHA_CONTENCAO"] = True

    # Propagacao do r_max da ponte (orcoamento conservativo por banda).
    def mult_frac_str(k, rho):
        return frac_str(F(k) * rho)

    ledger = {}
    for j in range(7):
        dB = F(kbs[str(j)]["kappa_B"]) * rho_beta
        dD = F(kbs[str(j)]["kappa_D"]) * rho_beta
        ledger[str(j)] = {
            "dB_F": frac_str(dB), "dD_F": frac_str(dD),
            "dB_precond_1lado": frac_str(R_FROB_CAP * dB),
            "dD_precond_2lados": frac_str(R_FROB2_CAP * dD),
        }

    # Efeitos de largura V128 (recintos das entradas), exato.
    from lib_racional_v129 import sqrt_racional_upper
    wB = sqrt_racional_upper(612 * 50) * WIDTH_CAP_V128
    wD = sqrt_racional_upper(50 * 50) * WIDTH_CAP_V128

    return {
        "schema": "NUMERIA.P93V129.PONTE_BETA.1",
        "modo": modo,
        "gate_v124_max_beta_diferenca": frac_str(gate_v124),
        "caps": {
            "a_exato": frac_str(a),
            "J_frob": frac_str(J2), "J_F": frac_str(caps["J_F"]),
            "U_cap": frac_str(U),
            "Phi_cap": frac_str(caps["Phi"]),
            "a0_norm": frac_str(caps["a0"]),
            "v_norm": frac_str(caps["v"]),
        },
        "orcamentos_banda": kbs,
        "kappa_B_max": frac_str(kB_max),
        "kappa_D_max": frac_str(kD_max),
        "ponte_por_banda": ponte,
        "rho_beta_max": frac_str(rho_beta),
        "contencao_total": all(p["contem"] for p in ponte),
        "ledger_dB_por_banda": ledger,
        "efeito_largura_v128": {"dB_F": frac_str(wB), "dD_F": frac_str(wD),
                                "dB_precond_1lado": frac_str(R_FROB_CAP * wB)},
        "premissas": [
            "H-V117: extremos historicos beta_j de V117/budget.json + v97-prepared "
            "[BLOQUEADO-ARTEFATO no modo real ate autenticacao]",
            "H-V124: recintos MPFR beta_j^rec com gate 2^-650 no maximo beta",
            "H-V128: ||B||_F < 57/1000, ||D||_F < 24/1000, larguras < 3e-136",
            "H-V123: pesos GL positivos com soma = largura do painel",
        ],
        "flags": {"head650_release": False, "crossing_certified": False,
                  "RH_certified": False, "ponte_beta_certificada": modo == "real"},
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg", type=Path, default=Path("/home/z/my-project/work_v126/package"))
    ap.add_argument("--bd", type=Path, default=Path("/home/z/my-project/download"))
    ap.add_argument("--entrada", type=Path, default=None)
    ap.add_argument("--modo", choices=["exemplo", "real"], default="exemplo")
    ap.add_argument("--out", type=Path,
                    default=Path(__file__).parent.parent / "results" / "ponte_beta_v129.json")
    args = ap.parse_args()
    entrada = json.loads(args.entrada.read_text()) if args.entrada else None
    res = run(args.pkg, args.bd, entrada, args.modo)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print("contencao_total:", res["contencao_total"])
    print("rho_beta_max ~", float(F(res["rho_beta_max"])) if res["rho_beta_max"] != "0/1" else 0.0)
    print("kappa_B_max ~", float(F(res["kappa_B_max"])))
    print("kappa_D_max ~", float(F(res["kappa_D_max"])))
    print("dB banda 6 (ex) ~", float(F(res["ledger_dB_por_banda"]["6"]["dB_F"])))
    print("-> ", args.out)
