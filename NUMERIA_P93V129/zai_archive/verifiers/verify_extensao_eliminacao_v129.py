"""NUMERIA P93-V129 -- Objetivo 4: extensao da eliminacao analitica dos 78 paineis.

Refinamento da cota V127 via cotas afiadas de Bessel esferico (Lemas V129-B1/B2
+ expansao de Legendre), substituindo o resto de Taylor de ordem 1199 pela
SUP-NORMA EXATA DA CAUDA de Legendre de grau >= 1200 (paridade casada):

    r_Taylor(T)  = 2*(1568/1000*T)^1200/1200!            [V127, reproduzida]
    r_ext(x)     <= t_1200(x)/(1 - q(x)),  x = a*T       [V129, Teorema T6.2]
        t_1200(x) = 2401 * B1(1200,x),  q(x) = (x/2)/2401 < 1

valida enquanto B1(1200,x) <= B2(1200) (verificado exatamente) e x < 4802.
Orcamentos operadores com as MESMAS premissas V127 (P1: ||k_t|| <= 2;
P2: |s - beta| <= 22; P3: pesos GL positivos com soma T):

    B_ext(T) = 44*T*r_ext,   D_ext(T) = 22*T*r_ext^2,
    precond 1 lado: 10^57*B_ext + D_ext;  precond 2 lados: 10^114*(B_ext + D_ext).

Metodo em duas fases (o certificado e SEMPRE exato; floats so buscam):
  Fase PROBE (flutuante, log10, rotulada como busca): varredura de T em [240,1200]
  para localizar os candidatos T*_{22} e T*_{80}.
  Fase CERTIFICADO (exata): avaliacao racional de r_ext e dos orcamentos em
  T = 240, nos candidatos e nos vizinhos que delimitam o corte; comparacoes
  exatas de fracoes decidem.

Nenhuma aproximacao numerica e usada como demonstracao.
"""
import argparse
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from lib_racional_v129 import (BANDS, B_BUDGET_V127, D_BUDGET_V127,
                               PRECOND_BUDGET_V127, R_FROB2_CAP, R_FROB_CAP,
                               bessel_cota_B1, bessel_cota_B2,
                               duplo_fatorial_impar, frac_str, r_taylor_v127)
import extrair_v129

DF_2401 = duplo_fatorial_impar(1200)  # 2401!! exato
LOG10_DF2401 = sum(math.log10(k) for k in range(1, 2402, 2))  # probe


def log10_B1_1200(x_float: float) -> float:
    """log10 de B1(1200, x) — apenas para a varredura PROBE."""
    return 1200 * math.log10(x_float) + (x_float ** 2 / 4806) / math.log(10) \
        - LOG10_DF2401


def r_ext_x_exato(x: F) -> dict:
    """Cota rigorosa EXATA da cauda Q600 em x (paridade casada, n >= 1200)."""
    if x == 0:
        return {"r_ext": F(0), "metodo": "cauda nula"}
    B1 = bessel_cota_B1(1200, x)
    B2 = bessel_cota_B2(1200)
    q = x / F(2401)
    if B1 <= B2 and q < 1:
        t1200 = F(2401) * B1
        return {"r_ext": t1200 / (1 - q), "metodo": "geometrico B1",
                "B1_le_B2": True, "q_menor_1": q < 1}
    return {"r_ext": None, "metodo": "regime nao geometrico",
            "B1_le_B2": B1 <= B2, "q_menor_1": q < 1}


def orcamentos_exatos(T: F, r: F) -> dict:
    b = 44 * T * r
    d = 22 * T * r * r
    return {"B": b, "D": d,
            "precond_1lado": R_FROB_CAP * b + d,
            "precond_2lados": R_FROB2_CAP * (b + d)}


def log10f(x: F):
    return math.log10(x.numerator) - math.log10(x.denominator) if x > 0 else float("-inf")


def run(pkg: Path, bd: Path) -> dict:
    dados = extrair_v129.carregar(pkg, bd)
    a = dados["a"]
    a_float = float(a)
    T0 = F(240)

    # ---- (V1) reproducao exata do orcamento V127 em T = 240 -----------------
    r240 = r_taylor_v127(T0)
    o240 = orcamentos_exatos(T0, r240)
    v127_ok = (o240["B"] < B_BUDGET_V127 and o240["D"] < D_BUDGET_V127 and
               o240["precond_1lado"] < PRECOND_BUDGET_V127)

    # ---- Fase PROBE: varredura flutuante em log10 ---------------------------
    scan_probe = []
    cand22, cand80 = None, None
    T = 240
    while T <= 1200:
        x = a_float * T
        lB1 = log10_B1_1200(x)
        lq = math.log10(x / 2401)
        lrext = math.log10(2401) + lB1 - math.log10(1 - x / 2401)
        lB = math.log10(44) + math.log10(T) + lrext
        lp2 = 114 + lB  # precond 2 lados (dominado por B quando B >> D)
        scan_probe.append({"T": T, "log10_B": round(lB, 2),
                           "log10_precond_2lados": round(lp2, 2)})
        if cand22 is None and lp2 >= -22:
            cand22 = T
        if cand80 is None and lB >= -80:
            cand80 = T
        if cand22 is not None and cand80 is not None:
            break
        T += 1

    # ---- Fase CERTIFICADO: exato nos pontos decisivos -----------------------
    def cert(T_int):
        T = F(T_int)
        x = a * T
        e = r_ext_x_exato(x)
        if e["r_ext"] is None:
            return {"T": frac_str(T), "certificado": False,
                    "motivo": "fora do regime geometrico B1",
                    "B1_le_B2": e["B1_le_B2"], "q_menor_1": e["q_menor_1"]}
        o = orcamentos_exatos(T, e["r_ext"])
        return {"T": frac_str(T), "T_float": float(T), "certificado": True,
                "x": frac_str(x), "r_ext": frac_str(e["r_ext"]),
                "metodo": e["metodo"], "B1_le_B2": e["B1_le_B2"],
                "log10_B_ext": round(log10f(o["B"]), 2),
                "log10_D_ext": round(log10f(o["D"]), 2),
                "B_ext_menor_1e-80": o["B"] < B_BUDGET_V127,
                "D_ext_menor_1e-165": o["D"] < D_BUDGET_V127,
                "precond_1lado_menor_1e-22": o["precond_1lado"] < PRECOND_BUDGET_V127,
                "precond_2lados_menor_1e-22": o["precond_2lados"] < PRECOND_BUDGET_V127}

    T22 = cand22 if cand22 else 1201
    T80 = cand80 if cand80 else 1201
    pontos = [cert(240), cert(T22 - 1), cert(T22), cert(T80 - 1), cert(T80)]

    # T* exato = maior T com certificado aprovado (varredura exata de T ≤ 1 ao
    # redor do candidato ate a borda aprovada; no maximo 3 chamadas exatas).
    Tstar22 = None
    for T_int in range(T22 - 1, T22 - 6, -1):
        c = cert(T_int)
        if c["certificado"] and c["precond_2lados_menor_1e-22"]:
            Tstar22 = T_int
            break
    Tstar80 = None
    for T_int in range(T80 - 1, T80 - 6, -1):
        c = cert(T_int)
        if c["certificado"] and c["B_ext_menor_1e-80"]:
            Tstar80 = T_int
            break

    # ---- (V4) elegibilidade por banda ---------------------------------------
    bandas = []
    for j in range(7):
        l, r_ = BANDS[j], BANDS[j + 1]
        bandas.append({
            "banda": j, "intervalo": [frac_str(l), frac_str(r_)],
            "totalmente_elegivel_Tstar22": Tstar22 is not None and r_ <= Tstar22,
            "totalmente_elegivel_Tstar80": Tstar80 is not None and r_ <= Tstar80,
        })

    return {
        "schema": "NUMERIA.P93V129.EXTENSAO_ELIMINACAO.1",
        "a_exato": frac_str(a),
        "V1_reproducao_v127": {
            "r_taylor_240": frac_str(r240),
            "log10_r_taylor_240": round(log10f(r240), 1),
            "log10_B_240": round(log10f(o240["B"]), 1),
            "log10_D_240": round(log10f(o240["D"]), 1),
            "b_menor_1e-80": o240["B"] < B_BUDGET_V127,
            "d_menor_1e-165": o240["D"] < D_BUDGET_V127,
            "precond_1lado_menor_1e-22": o240["precond_1lado"] < PRECOND_BUDGET_V127,
            "reproduz_v127": v127_ok,
        },
        "V2_refinamento_240": pontos[0],
        "V3_cortes": {
            "Tstar_precond_2lados_1e-22": Tstar22,
            "Tstar_B_1e-80": Tstar80,
            "cand_probe_22": cand22, "cand_probe_80": cand80,
            "pontos_certificados": pontos,
        },
        "V4_bandas": bandas,
        "probe_varredura_resumo": scan_probe[::20] + [scan_probe[-1]],
        "premissas": [
            "P1 (V127): ||k_t|| <= 2", "P2 (V127): |s - beta| <= 22",
            "P3 (V127): pesos GL positivos com soma T",
            "Lema V129-L1: e^{ixu} = sum (2n+1) i^n j_n(x) P_n(u)",
            "Lema V129-B1: |j_n(x)| <= (x/2)^n e^{x^2/(4n+6)}/(2n+1)!!",
            "Lema V129-B2: |j_n(x)| <= 1/sqrt(2n+1)",
        ],
        "flags": {"head650_release": False, "crossing_certified": False,
                  "RH_certified": False},
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg", type=Path, default=Path("/home/z/my-project/work_v126/package"))
    ap.add_argument("--bd", type=Path, default=Path("/home/z/my-project/download"))
    ap.add_argument("--out", type=Path,
                    default=Path(__file__).parent.parent / "results" / "extensao_eliminacao_v129.json")
    args = ap.parse_args()
    res = run(args.pkg, args.bd)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    v1, v2, v3 = res["V1_reproducao_v127"], res["V2_refinamento_240"], res["V3_cortes"]
    print("V1 reproduz V127:", v1["reproduz_v127"], "| log10 B =", v1["log10_B_240"],
          "| log10 D =", v1["log10_D_240"])
    print("V2 log10 r_ext(240) =", v2["log10_B_ext"], "(via B_ext) | cert:", v2["certificado"])
    print("V2 precond 2 lados < 1e-22:", v2["precond_2lados_menor_1e-22"])
    print("V3 T*_{22} =", v3["Tstar_precond_2lados_1e-22"], "| T*_{80} =", v3["Tstar_B_1e-80"])
    print("-> ", args.out)
