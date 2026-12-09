"""NUMERIA P93-V129 -- extracao de quantidades certificadas dos artefatos locais.

Fontes (autenticadas por SHA-256, conforme README V127):
  - blocks_bd.json  : evidencia V126 (painel 0), SHA 3ed46bca...20670
  - responses.json  : respostas de momento V126, SHA ec6f16a2...bda3

Extrai, em aritmetica exata:
  a        : parametro de escala exato (width_exact);
  J_F2     : cota superior exata de ||J||_F^2 por paridade (geometria V116,
             600 recintos por paridade na malha 2^-768);
  U_cap    : cota superior exata para |u_m(t)| sobre as 4320 respostas
             arquivadas (12 direcoes x 180 abscissas x 2 paridades);
  a,b,caps : conferencia do painel 0 (largura 1/4, 144 nos).
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

W_SHA = "1f795dbd1779c867b6e094dcdd21bed9b7b962a4ac158577940b879837384d82"
R_SHA = "ec6f16a2fe776173daa93d74bf4a0b6847877cbb9a758a66c719f7537a90bda3"
BD_SHA = "3ed46bca4b05caa5f3c9c728f4eab64da22d5fb0e3ce8dec0fca6b1b25920670"

S768 = 1 << 768


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def req(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def carregar(dir_pkg: Path, dir_bd: Path) -> dict:
    rp = dir_pkg / "responses.json"
    bp = dir_bd
    req(sha(rp) == R_SHA, "responses.json hash")
    # blocks_bd.json pode estar em dir_bd (nome NUMERIA_P93V126_BLOCKS_BD.json)
    candidatos = [bp / "blocks_bd.json", bp / "NUMERIA_P93V126_BLOCKS_BD.json",
                  dir_pkg / "results" / "blocks_bd.json"]
    bp_used = next((c for c in candidatos if c.exists()), None)
    req(bp_used is not None, "blocks_bd.json nao encontrado")
    req(sha(bp_used) == BD_SHA, "blocks_bd.json hash")
    bd = json.loads(bp_used.read_text())
    r = json.loads(rp.read_text())

    a = F(bd["a_width_exact"])
    req(0 < a < F(2), "a em (0,2)")

    # ||J||_F^2 por paridade: geometria J_intervals_lattice (50x12 por paridade).
    J2 = {}
    for g in r["geometry"]:
        p = g["parity"]
        tot = F(0)
        n_entradas = 0
        for linha in g["J_intervals_lattice"]:
            for par in linha:
                lo, hi = int(par[0]), int(par[1])
                req(lo <= hi, "recinto J ordenado")
                m = max(abs(lo), abs(hi))
                tot += F(m) * F(m) / F(S768 * S768)
                n_entradas += 1
        req(n_entradas == 600, "600 acoplamentos por paridade")
        J2[p] = tot

    # U_cap: maximo absoluto sobre todas as respostas u arquivadas (4320).
    U = F(0)
    n_resp = 0
    for s in r["samples"]:
        for p in (0, 1):
            for k in range(12):
                par = s["responses"][str(p)][k] if isinstance(s["responses"], dict) else s["responses"][p][k]
                lo, hi = int(par[0]), int(par[1])
                req(lo <= hi, "recinto u ordenado")
                U = max(U, F(max(abs(lo), abs(hi))) / S768)
                n_resp += 1
    req(n_resp == 4320, "4320 respostas")

    # Conferencias do painel 0.
    g0 = bd["panel0_gl144"]
    half = F(int(g0["half"][0]), S768), F(int(g0["half"][1]), S768)
    req(half[0] <= F(1, 8) <= half[1], "meia-largura do painel 0 recobre 1/8")

    # Verificacoes do fluxo.
    req(bd["modes"] == 50 and bd["degree"] == 1299, "50 modos, grau 1299")
    req(bd["flags"]["RH_certified"] is False, "bandeira RH_certified falsa")

    return {
        "a": a,
        "J_frob2_por_paridade": J2,
        "U_cap": U,
        "n_respostas": n_resp,
        "half_painel0": half,
        "fontes": {"responses.json": R_SHA, "blocks_bd.json": BD_SHA},
    }


if __name__ == "__main__":
    pkg = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/home/z/my-project/work_v126/package")
    bd = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("/home/z/my-project/download")
    d = carregar(pkg, bd)
    print("a =", d["a"].numerator.bit_length(), "bits (exato)")
    print("||J||_F^2 (par)  <", float(d["J_frob2_por_paridade"][0]))
    print("||J||_F^2 (impar)<", float(d["J_frob2_por_paridade"][1]))
    print("U_cap =", float(d["U_cap"]))
    print("respostas:", d["n_respostas"], "| half painel 0 ~", float(d["half_painel0"][1]))
