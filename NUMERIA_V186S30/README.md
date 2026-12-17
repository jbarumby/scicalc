# NUMERIA V186S30 — continuação real da S27C

S27C e S29 são consolidações independentes, com quatro blocos reais idênticos.
S30 recupera as transformações históricas, monta K400 (N1000, 1012 coordenadas por paridade) e verifica o Schur 150+250 nas duas paridades, **sob premissas analíticas históricas**. Não é prova de RH.

- PROOF_V186S30.md: demonstração, escopo e lacunas.
- RESULTS_V186S30.json: resumo e hashes.
- final/: matrizes reais K400, complemento Schur250, testemunhas W250 e recibos (ZIP completo).
- replay_inputs/: testemunhas S24 autênticas e algoritmo S26, suficientes para reexecutar a verificação final, sem refazer toda a quadratura.
- PREFLIGHT.json, DEBITS.json, REPLAY.json: auditorias exatas normal/-O.
- assemble_real.py, refresh_metric.py, audit_inputs.py, audit_debits.py, verify_final.py: código de reprodução.
- logs/: execuções e 5 testes em cada modo.

## Verificar o certificado entregue

Após descompactar o ZIP completo, na pasta NUMERIA_V186S30:

    python verify_final.py replay_inputs final replay_novo.json
    python -O verify_final.py replay_inputs final replay_novo_O.json
    cmp replay_novo.json replay_novo_O.json
    python test_s30.py
    python -O test_s30.py

A verificação não requer numpy nem python-flint. O ZIP leve omite as matrizes grandes final/K400 e final/SCHUR250; use o completo para replay.

## Reconstruir desde os dados originais

Extrair os ZIPs S14/S15/S16/S20/S24/S26 em inputs, preservando as pastas; manter os ZIPs S20/S24/S26 no diretório ancestors (ou inputs). Obter os artefatos Actions:

| Artefato | Run | Nome local |
|---|---|---|
| 17154072473 | 50135794858 | inputs/NUMERIA_V186S27C_DADOS.zip |
| 17155586836 | 50135468535 | inputs/S29_sums.zip |
| 16841313445 | 49460195371 | inputs/v108_candidate_actions.zip |
| 16934648325 | 49655951573 | inputs/J3600.zip |

Extrair os dois primeiros para inputs/codex e inputs/s29, respectivamente. Não extrair os dois últimos. Verifique os hashes em assemble_real.py / audit_inputs.py. Compile os kernels históricos na pasta inputs/NUMERIA_V186S24:

    g++ -O3 -fopenmp cross_parallel.cpp -lgmpxx -lgmp -o cross_gmp
    g++ -O3 -fopenmp metric_gmp.cpp -lgmpxx -lgmp -o metric_gmp

Execute de NUMERIA_V186S30, ajustando os caminhos de inputs e ancestors (a reconstrução usa numpy somente para a proposta do W250):

    python audit_inputs.py ../inputs ../../ancestors PREFLIGHT_replay.json
    python audit_debits.py ../inputs DEBITS_replay.json
    OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 python assemble_real.py ../inputs inherited
    OPENBLAS_NUM_THREADS=1 python refresh_metric.py ../inputs inherited final_replay
    python verify_final.py ../inputs final_replay REPLAY_repro.json

Na árvore GitHub as matrizes volumosas e testemunhas históricas ficam nos ZIPs da Library; não são novamente enviadas ao Git para evitar arquivos duplicados. Os hashes autênticos e o código de reprodução estão no repositório.
