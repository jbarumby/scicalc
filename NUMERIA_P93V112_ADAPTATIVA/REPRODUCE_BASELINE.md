# Reprodução do precondicionador baseline V108

Os scripts desta pasta reproduzem/validam o precondicionador dyádico reutilizável da cabeça V97/V108, sem reexecutar a quadratura. A reprodução precisa da árvore-fonte e dos dados locais V97 que deram origem ao certificado; os caminhos são configuráveis por variáveis de ambiente:

- `NUMERIA_V97_ROOT`: checkout com módulos V97/V93B/V93A (padrão `/tmp/scicalc-v97`);
- `NUMERIA_V97_FINAL`: pacote final V97 contendo `joint.json.gz`, `ordinary.json.gz` e `SHA256SUMS` (padrão `/tmp/NUMERIA_P93V97_final`);
- `NUMERIA_V112_FACTOR_OUT`: caminho do artefato compactado (padrão `/tmp/NUMERIA_P93V112_ADAPTATIVA/v108-reusable-congruence.json.gz`).

Com `python-flint` instalado e o ambiente V97 presente, executar nesta ordem:

```sh
python3 scripts/factor_v108_once.py
python3 scripts/cache_v108_baseline.py
python3 scripts/verify_saved_factor.py
```

A primeira etapa gera uma única transformação triangular exata para cada paridade e verifica sua congruência em Arb; a segunda calcula os pisos de dominância do baseline transformado e os associa ao artefato; a terceira reabre o arquivo compactado e repete a prova da congruência. A verificação final deve reportar `certified: true`, dimensão 612 e precisão 768 para as paridades 0 e 1. As etapas não repetem quadratura e não reaplicam o débito GL ordinário.

O artefato atualmente validado é `v108-reusable-congruence.json.gz`, SHA-256 `b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed`; seu resumo legível está em `v108-reusable-congruence-summary.json`. O fator não é uma fatoração simbólica exata `H=LL*`: é uma congruência dyádica fixa certificada por recintos Arb de `R*HR`.

## Limite matemático

Isto certifica somente a cabeça antiga 600+12. Não há no pacote recintos Arb reais para `G,K,Z,M` da correção direcional nem blocos de acoplamento aos 200 modos novos. Logo, estes scripts não certificam a correção V112, o cruzamento de 23, nem a matriz 800+12. O critério Woodbury/Schur em `NUMERIA_P93V112_WOODBURY_GATE.md` permanece um método/pré-requisito, não evidência de que a nova cabeça passou.
