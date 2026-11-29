# NUMERIA–RIEMANN P93-V.55

A cabeça direta de posto zero está certificada até **2.500 modos por paridade**. A certificação de 2.250 por congruência dirigida forneceu o checkpoint para a extensão por complemento de Schur. O cruzamento de \(16=2^4\) na janela racional exige completar a cabeça de 3.150 modos e verificar a combinação com a cauda infinita.

## Resultados executados

| Evidência | Maior prefixo por paridade | Método |
| --- | ---: | --- |
| V.47, base e reforçada | 1.500 | Certificados históricos das respectivas compressões |
| V.49 | 2.000 | Compressão da condição de Schur exterior |
| V.52 | 600 | Maioração da concentração por painéis |
| V.53, postos 0 e 16 | 400 e 200 | Controle de traço com as colunas explícitas debitadas no posto 16 |
| V.54, posto 16 | 600 | Complemento reduzido com resíduo certificado |
| V.55, postos 0, 4, 8, 16 e 32 | 400 | Comparação Arb dos cinco postos, também executada em 200 modos |
| V.55, posto 0, montagem própria | 800 | Congruência dirigida e restauração dos recintos, também executada em 600 modos |
| V.55, posto 0, transferência | 2.000 | Comparação exata na ordem de Loewner com a V.49 |
| V.55, posto 0, cabeça de 2.250 | 2.250 | Congruência dirigida nas duas paridades |
| V.55, posto 0, cabeça de 2.500 | 2.500 | Complementos de Schur de ordem 250 reaproveitando os pisos de 2.250 |

Os cinco postos passaram em 200 e 400 modos, nas duas paridades. Em 400 modos, o posto zero obteve o melhor piso absoluto certificado na pior paridade. Os pisos par e ímpar são aproximadamente \(2,267\cdot 10^{-75}\) e \(3,308\cdot 10^{-71}\). Os valores diádicos, os pisos das cabeças residuais e dos complementos reduzidos e as cotas da norma de Frobenius do resíduo constam no certificado. O par de verificações levou 18,15 s em posto zero e entre 29,25 e 38,81 s em postos positivos. O pico acumulado do processo na comparação foi 643.292 KiB, incluindo a montagem comum. [Comparação de postos](certificates/rank_comparison.json) · [Medições](certificates/rank_comparison_timing.json)

A transferência usa os mesmos débitos fora da última banda espectral. Nos 17 painéis de \([4250,4500]\), a razão entre o multiplicador majorado da V.55 de posto zero e o multiplicador da V.49 ficou abaixo de 0,151, por desigualdades racionais exatas. Isso transfere os prefixos certificados da V.49. Para estender a matriz, ainda é preciso reconstruir ou restaurar os recintos dos blocos usados na montagem. [Transferência](certificates/transfer_rank0.json) · [Progressão direta](certificates/progression.json)

Os cinco runs históricos terminaram com sucesso. A auditoria verificou o SHA-256 de sete ZIPs contra os digests do GitHub Actions e conferiu 81 arquivos incorporados. Os dois artefatos da V.53 vieram sem manifesto próprio. O registro local contém os hashes de cada arquivo e a proveniência dos ZIPs. Foram reproduzidos os orçamentos analíticos relevantes sem repetir as montagens pesadas. [Proveniência histórica](evidence/github_actions.json)

Reproduzimos o déficit espectral de 1.600 a 4.500 e de 4.500 a \(10^6\), além do certificado de absorção do termo de borda. Na segunda faixa, a aritmética Arb a 128 bits confirmou as 9.833 folhas tabuladas, as 681.817 folhas nas lacunas e a cota de Binet além de \(10^6\). [Faixa de 1.600 a 4.500](../NUMERIA_P93V40/v38_audit.json) · [Faixa a partir de 4.500](../NUMERIA_P93V40/spectral_replay.json) · [Certificado de borda](../NUMERIA_P93V40/edge_schur_complement.json)

## Parâmetros e reprodução

Use \(T=4500\), localização de 600 modos, \(c=1387/1000\), a meia-largura racional histórica registrada no certificado, GL120 e Arb a 512 bits. O módulo de progressão também aceita 768 e 1.024 bits para diagnósticos de arredondamento. O corte exterior permanece em 3.150 modos por paridade. [Auditoria analítica](analytic_audit.json)

Execute da raiz do repositório com as dependências fixadas nas etapas anteriores.

```bash
python -m pip install -r NUMERIA_P93V40/requirements.txt
(cd NUMERIA_P93V39 && sha256sum -c SHA256SUMS.txt)
sha256sum -c NUMERIA_P93V40/SHA256SUMS
sha256sum -c NUMERIA_P93V55_ADAPTIVE/SHA256SUMS
python -m unittest discover -s NUMERIA_P93V55_ADAPTIVE -t . -v
python -O -m unittest discover -s NUMERIA_P93V55_ADAPTIVE -t . -v
python -O -m NUMERIA_P93V55_ADAPTIVE.analytic_audit \
  --verify NUMERIA_P93V55_ADAPTIVE/analytic_audit.json
python -O -m NUMERIA_P93V55_ADAPTIVE.transfer_rank0 \
  --verify NUMERIA_P93V55_ADAPTIVE/certificates/transfer_rank0.json
python -O -m NUMERIA_P93V40.v38_audit --verify NUMERIA_P93V40/v38_audit.json
python -O -m NUMERIA_P93V40.spectral_replay --verify NUMERIA_P93V40/spectral_replay.json
python -O -m NUMERIA_P93V40.edge_schur --verify NUMERIA_P93V40/edge_schur_complement.json
```

A comparação até 400 modos e a progressão direta até 800 são reproduzíveis com os comandos abaixo. A progressão grava os recintos das matrizes em arquivos comprimidos, compara a restauração entrada a entrada e preserva os blocos nas ampliações.

```bash
export OPENBLAS_NUM_THREADS=1
python -u -O -m NUMERIA_P93V55_ADAPTIVE.scan --modes 400 --out results/scan
python -u -O -m NUMERIA_P93V55_ADAPTIVE.progress --target 800 --rank 0 --bits 512 \
  --out results/direct --checkpoints checkpoints
```

Para retomar, use `--resume`, `--resume-modes` e `--resume-sha256` com o arquivo `head-<N>-rank-<r>-p<bits>.gz`, suas dimensões e o digest `data_sha256` obtido de um registro de execução confiável. O digest se refere ao conteúdo descomprimido. O verificador exige os parâmetros e a montagem correspondentes. Os binários originais de 600 e 800 ficaram no armazenamento temporário da execução local. Esta branch preserva seus certificados JSON e o workflow publica o último checkpoint validado como artefato de execução. [Workflow](../.github/workflows/numeria-p93v55-adaptive.yml) · [Execução para 2.250 modos](https://github.com/jbarumby/scicalc/actions/runs/46287516817)

A extensão de 2.250 a 2.500 terminou com sucesso em posto zero e certificou pisos absolutos de cerca de \(1,100\cdot10^{-75}\) e \(1,610\cdot10^{-71}\) nos setores par e ímpar. O workflow validou os dois ZIPs da etapa de 2.250 e o SHA-256 do conteúdo descomprimido antes da retomada. A próxima execução retoma o checkpoint de 2.500 com `--resume-proof` e verifica 2.750, 3.000 e 3.150. Se uma etapa ficar inconclusiva, o workflow registra o diagnóstico e disponibiliza o último checkpoint certificado produzido na execução. [Execução de 2.500](https://github.com/jbarumby/scicalc/actions/runs/46292170202) · [Proveniência](evidence/v55_recent_runs.json) · [Demonstração da extensão](PROOF.md#ampliação-com-o-piso-do-prefixo-anterior)

## Escopo matemático

O alvo é a positividade da condição de Schur direta em toda a cabeça de 3.150 modos de cada paridade. A conclusão para a janela exige ainda validar a aplicação conjunta do piso do complemento infinito, dos débitos cruzados e da transferência na borda de 16. O resultado para a janela abrangeria um espaço de funções de dimensão infinita com suporte de largura limitada. Uma prova da Hipótese de Riemann exigiria positividade para a classe completa de funções de teste do critério de Weil. [Demonstração](PROOF.md) · [LaTeX](PROOF.tex) · [Condições e pendências](LEDGER.md)

O módulo `final_crossing` exige a progressão autenticada de 3.150 nas duas paridades e verifica seu vínculo com os parâmetros e as estimativas exteriores. Uma execução retomada conserva o certificado de origem em `resumed_from.json`. A opção `--replay-spectral` reproduz as cotas de déficit em Arb antes de emitir o relatório da janela. O verificador rejeitou a progressão parcial de 2.500 modos. [Verificador da janela](final_crossing.py)
