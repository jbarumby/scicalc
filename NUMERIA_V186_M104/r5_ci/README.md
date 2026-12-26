# Reprodução integral da R5

Em Python 3.12 com `python-flint==0.9.0`, execute nesta pasta

```sh
sha256sum -c SHA256SUMS
python replay_r5.py --output ../../r5-results
```

O destino deve estar livre dos JSON que serão gerados. A opção
`--parity 1` ou `--parity 0` seleciona um único setor, como nas duas
tarefas `replay-r5` do GitHub Actions. A opção `--tests-only` encerra
após verificar as entradas, as referências e os testes da R5 em Python
normal e otimizado.

O lançador usa `replay.prepare` para autenticar M53, M45, M31 e os
cinco ZIP históricos. Executa o mesmo `r5.py` a 2048 bits em uma
pasta temporária, incluindo as quatro bandas, as duas larguras ímpares,
a largura par e os testes de 103 e 104. O controle de largura 1/1000
no prefixo ímpar 104 deve permanecer inconclusivo. A CI só aceita o
resultado após verificação estrutural e igualdade integral dos bytes
com o respectivo `r5-1.json` ou `r5-0.json`. O artefato contém o JSON
recalculado. O alcance continua restrito à forma em
$E_h\oplus Q_{600}$. L2, L3 e RH permanecem false.

## Procedência

Os seis arquivos em `vendor/` são cópias integrais dos membros abaixo,
conferidas com o manifesto do ZIP original `NUMERIA_V186_M104R4.zip`.
O diretório foi achatado para preservar os imports por nome de módulo.
A CI confere os hashes com `vendor.sha256`, cujo digest está fixado no
lançador. A execução independe de anexos e de caminhos locais externos.

| Origem dentro de NUMERIA_V186_M104R4 | Módulos |
|---|---|
| raiz | stage4.py |
| deps/NUMERIA_V186_M104R3 | stage3.py |
| deps/NUMERIA_V186_M104R2 | stage2.py |
| deps/NUMERIA_V186_M104R | m96r.py, localize96.py, certify96.py |

SHA-256 do ZIP original
`42589782ee54b2969dacce87efe84e5af9864efa6d8a578f04b5f3fce523bbb3`.

SHA-256 do SHA256SUMS original
`29c36f15afa0ca9193a728a23f4aeab7b80ade0616578854cf895157b489b917`.
