# NUMERIA P93–V185-E — auditoria local e runner Arb

Branch derivada do PR #126. Não modifica main, não sobrescreve matrizes históricas e não libera a cabeça estendida.

Resultados locais reexecutados: 40/40 adições de extremos (5.296.000 extremos); 48/48 grupos V143 e 15/15 grupos V182; transformação V142; GL144 racional; fontes V122/V108/V116; novos produtos densos da cabeça de 612 por paridade com R exato na malha 2^-800; testemunhos Schur condicionais. Novo teste MPFR/inteiros da fórmula finita de Hankel: 112/112 recintos contidos em 14 nós de sete painéis. Consulte PROOF.md e local-audit.json. Os dados históricos volumosos e os scripts/logs completos da auditoria local são distribuídos em ZIP separado, não inseridos no Git.

O ambiente local não instalou python-flint 0.9.0. O novo workflow usa Python 3.12 e recupera o artefato prepared do run V97 47713210317, validando os membros históricos por SHA. Há três escopos separados: teste Arb público de parcelas cruas em sete painéis; piloto enriquecido com Bessel cilíndrica; geração de B cru para os cinco painéis V182, a cotejar localmente com R original. Resultados de jobs ainda não concluídos não são contabilizados.

Uso local (checkout histórico f0be347e9bf33ce37e1e094308253d61df189557 no PYTHONPATH):

```sh
python -m NUMERIA_P93V185E.arb_pilot --prepared PREP --out pilot --panels 109,110,114,150,332,333,348 --nodes 0,143 --gl144 V123/gl144.json --factor v108-reusable-congruence.json.gz
python -m NUMERIA_P93V185E.arb_pilot --prepared PREP --out raw --panels 110,111,112,113,114 --nodes all --backend historical
python -m NUMERIA_P93V185E.merge_raw_b raw raw-B.json.gz
python -m NUMERIA_P93V185B.compare_cross --archive NUMERIA_P93V182_MONTAGEM_DISCRETA_COMPLETA.zip --raw-B raw-B.json.gz --factor v108-reusable-congruence.json.gz --out c-audit.json
```

Checkpoints exigem o mesmo contexto, hash e backend; para mudar parâmetros, use um novo diretório. A recuperação do B por backend historical é distinta da verificação independente cilíndrica. O cotejo remoto não usa os arquivos privados de C/D e R. Ainda faltam a comparação de C com R original, os 248 painéis completos, a validade das cotas analíticas no mesmo operador e a certificação finita incondicional das duas matrizes de 662. Os flags permanecem conservadores.
