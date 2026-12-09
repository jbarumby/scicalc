"""NUMERIA P93-V129 -- Objetivo 5: alternativas a montagem explicita dos 270
paineis restantes.

Quantificacao exata (racional/inteira) de custo e estrutura das cinco
alternativas, com os teoremas correspondentes no relatorio (Secao 7):

  A1  Reuso em lote da fonte Bessel (V125/V126): nos 384 nos-fonte os
      1300 valores j_n sao compartilhados por TODOS os paineis; por painel
      restam apenas as 144 sequencias de janela. Contagens exatas.
  A2  Composicao de Schur com a cabeca certificada: por painel, os 600
      acoplamentos Legendre entram via o piso certificado da cabeca; a
      montagem nova e 62x50 (12 direcoes + 50 modos) e 50x50.
  A3  Eliminacao estendida (V129, Teorema T6.2): paineis com borda
      direita <= T* sao omitidos com orcamento carregado; fracoes exatas
      de alcance: 240/4500 (V127) vs T*/4500 (V129), T* ∈ {401, 440}.
  A4  Dominacao nula por painel (criterion D_pi ~ 0 com debito carregado):
      paineis com a*r_pi <= x* tem blocos abaixo dos pisos de erro.
  A5  Decomposicao por paridade/banda: 7 bandas x 2 paridades; o nucleo
      K_Q tem fator (-1)^p; contagens de blocos e de amostras de simbolo.
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from lib_racional_v129 import (BANDS, BAND_WIDTHS, GL_NODES_PER_PANEL,
                               N_A0, N_DIR, N_HEAD, N_MODES, frac_str)
from verify_extensao_eliminacao_v129 import r_ext_x_exato, log10f

GRAU = 1299            # grau maximo das sequencias de Bessel (V126)
N_SOURCE_NODES = 384   # nos-fonte V126
N_PANEIS_TOTAL = 349
N_PANEIS_SKIPPED_V127 = 78
N_PANEIS_RESTANTES = 270  # apos o painel 332 avaliado em V128
NOS_POR_PAINEL = 144
NOS_PAINEL = 144


def run(pkg: Path, bd: Path) -> dict:
    dados = __import__("extrair_v129").carregar(pkg, bd)
    a = dados["a"]

    # ---- A1: contagens exatas de avaliacoes de Bessel ----------------------
    seq_por_no = GRAU + 1  # j_0..j_1299
    por_painel_sem_reuso = (N_SOURCE_NODES + NOS_PAINEL) * seq_por_no
    lote_fonte_unico = N_SOURCE_NODES * seq_por_no
    total_270_sem_reuso = N_PANEIS_RESTANTES * por_painel_sem_reuso
    total_270_com_reuso = lote_fonte_unico + N_PANEIS_RESTANTES * NOS_PAINEL * seq_por_no
    economia_fonte = total_270_sem_reuso - total_270_com_reuso
    A1 = {"sequencias_por_no": seq_por_no,
          "nos_fonte_compartilhados": N_SOURCE_NODES,
          "fonte_lote_unico": lote_fonte_unico,
          "total_270_sem_reuso": total_270_sem_reuso,
          "total_270_com_reuso": total_270_com_reuso,
          "avaliacoes_economizadas": economia_fonte,
          "razao_economia": frac_str(F(economia_fonte, total_270_sem_reuso)),
          "teorema": "T7.1: o nucleo K_Q(s,t) separa as variaveis s (fontes) e "
                     "t (janela); os 384 nos-fonte sao comuns a todos os paineis"}

    # ---- A2: dimensoes do Schur com cabeca certificada ---------------------
    blocos_por_painel_cheio = {"B": [N_A0, N_MODES], "D": [N_MODES, N_MODES]}
    blocos_por_painel_schur = {"B_novo": [N_DIR, N_MODES], "D": [N_MODES, N_MODES]}
    entradas_cheio = N_A0 * N_MODES + N_MODES * N_MODES
    entradas_schur = N_DIR * N_MODES + N_MODES * N_MODES
    A2 = {"entradas_por_painel_cheio": entradas_cheio,
          "entradas_por_painel_schur": entradas_schur,
          "razao": frac_str(F(entradas_schur, entradas_cheio)),
          "cabeca_reaproveitada": f"{N_HEAD} colunas x {N_MODES} via piso certificado",
          "teorema": "T7.2 (Schur): se a cabeca precondicionada tem piso certificado "
                     "e o complemento de Schur e certificado, a forma conjunta e "
                     "positiva; as 600 colunas Legendre nao sao remontadas por painel"}

    # ---- A3: alcance da eliminacao estendida -------------------------------
    a240 = F(240, 4500)
    a401 = F(401, 4500)
    a440 = F(440, 4500)
    A3 = {"alcance_v127": frac_str(a240), "alcance_v127_float": float(a240),
          "alcance_v129_Tstar22": frac_str(a401), "float": float(a401),
          "alcance_v129_Tstar80": frac_str(a440), "float80": float(a440),
          "fator_melhoria_22": frac_str(a401 / a240),
          "banda_0_totalmente_coberta_Tstar22": False,
          "paineis_v127": N_PANEIS_SKIPPED_V127,
          "paineis_restantes_v127": 271,
          "teorema": "T6.2: r_ext(x) <= 2401*B1(1200,x)/(1 - x/2401) enquanto "
                     "B1 <= B2 e x < 2401; orcamentos 44*T*r_ext e 22*T*r_ext^2"}

    # ---- A4: criterio de dominacao nula por painel -------------------------
    # limite pratico do regime geometrico: x < 2401 e B1(1200,x) <= B2(1200)
    x_limite = None
    x = F(400)
    while x < 2400:
        e = r_ext_x_exato(x)
        if e["r_ext"] is None:
            x_limite = x
            break
        x += 1
    A4 = {"x_limite_regime_geometrico_B1": frac_str(x_limite) if x_limite else ">=2400",
          "T_limite_correspondente": frac_str(x_limite / a) if x_limite else None,
          "criterio": "painel pi com a*r_pi <= x* e orcamento carregado "
                      "22*T*r_ext^2 < piso => blocos D_pi, B_pi dominados",
          "teorema": "T7.3 (debito em vez de zero): a omisso de um bloco com "
                     "norma <= delta degrada o piso em <= delta (Weyl); nunca "
                     "declarar zero"}

    # ---- A5: decomposicao por paridade/banda -------------------------------
    A5 = {"bandas": 7, "paridades": 2,
          "larguras_bandas": [frac_str(s) for s in BAND_WIDTHS],
          "blocos_por_painel_por_paridade": {"B": "612x50", "D": "50x50"},
          "amostras_simbolo_por_painel": 2 * NOS_POR_PAINEL,
          "fator_paridade_nucleo": "(-1)^p no termo (j_s k_t + k_s j_t)/(t+s)",
          "teorema": "T7.4: o nucleo K_Q e diagonal em paridade; os lotes "
                     "trabalham as duas paridades em passos independentes"}

    return {
        "schema": "NUMERIA.P93V129.ALTERNATIVAS_MONTAGEM.1",
        "A1_reuso_bessel": A1,
        "A2_schur_cabeca_certificada": A2,
        "A3_eliminacao_estendida": A3,
        "A4_dominacao_nula_por_painel": A4,
        "A5_paridade_banda": A5,
        "flags": {"head650_release": False, "crossing_certified": False,
                  "RH_certified": False},
    }


if __name__ == "__main__":
    ap = __import__("argparse").ArgumentParser()
    ap.add_argument("--pkg", type=Path, default=Path("/home/z/my-project/work_v126/package"))
    ap.add_argument("--bd", type=Path, default=Path("/home/z/my-project/download"))
    ap.add_argument("--out", type=Path,
                    default=Path(__file__).parent.parent / "results" / "alternativas_montagem_v129.json")
    args = ap.parse_args()
    res = run(args.pkg, args.bd)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    A1, A2, A3, A4 = res["A1_reuso_bessel"], res["A2_schur_cabeca_certificada"], \
        res["A3_eliminacao_estendida"], res["A4_dominacao_nula_por_painel"]
    print("A1: economia de avaliacoes de fonte:", A1["avaliacoes_economizadas"],
          "| razao:", A1["razao_economia"])
    print("A2: entradas/painel cheio -> Schur:", A2["entradas_por_painel_cheio"],
          "->", A2["entradas_por_painel_schur"], "| razao:", A2["razao"])
    print("A3: alcance", A3["alcance_v127_float"], "->", A3["float"],
          "(T*22) |", A3["float80"], "(T*80) | fator:", A3["fator_melhoria_22"])
    print("A4: x* limite do regime geometrico:", A4["x_limite_regime_geometrico_B1"])
    print("-> ", args.out)
