# NUMERIA–RIEMANN P93-V.79

A V.78 certificou o cruzamento de 17 na janela racional histórica com 3.230 modos por paridade. A V.79 aplica o teorema quantitativo da V.75 ao certificado final, calcula as extensões das V.76 e V.77 e certifica uma ampliação local pela reserva espectral que já constava da V.78. [Fechamento V.78](evidence/v78/crossing.json) · [Resultados exatos](results.json)

## Pisos e extensões

| Quantidade | Aproximação para leitura |
| --- | ---: |
| Piso inferior da cabeça par, restaurada e recertificada | \(1{,}03866117803684\cdot10^{-80}\) |
| Piso inferior da cabeça ímpar, restaurada e recertificada | \(1{,}71192450905437\cdot10^{-76}\) |
| Piso inferior da forma completa na janela V.78 | \(1{,}03853135756038\cdot10^{-80}\) |
| Aumento garantido da meia-largura pela V.76 | \(1{,}88614\cdot10^{-102}\) |
| Aumento garantido pela via escalar da V.77 | \(3{,}19824\cdot10^{-89}\) |
| Aumento garantido pela via direcional V.77 com controle uniforme | \(1{,}59932\cdot10^{-89}\) |
| Aumento garantido pela reserva reaproveitada na V.79 | \(7{,}10528\cdot10^{-86}\) |
| Piso da forma completa na janela ampliada pela V.79 | \(5{,}19265678780\cdot10^{-81}\) |

As mantissas e os expoentes diádicos e as novas larguras racionais estão no JSON. As casas decimais da tabela exibem os valores exatos com arredondamento para leitura. O piso da V.75 usa \(\min(\alpha,\mu)\,256000000/256032001\), com \(\mu=569999999999/10^{12}\), tomando o menor resultado das duas paridades. O orçamento de Schur autenticado controla o termo cruzado sem inverter o complemento infinito. [Resultados exatos](results.json) · [Teorema V.75](../NUMERIA_P93V75/README.md)

O piso \(\alpha\) vem das matrizes da largura original. A cabeça com débito direcional exige seu próprio piso depois de subtrair a correção. Usando apenas a cota uniforme de \(V\), o passo direcional garantido é menor do que o passo escalar da V.77. Na direção constante par, a contribuição por unidade de dilatação cai para menos de 248 quando se usa o orçamento de Schur como operador. Esse teste aceita cauda arbitrária para a direção selecionada. O vetor da menor margem espectral da cabeça inteira ainda precisa ser localizado e verificado no checkpoint. [Auditoria e majorante direcional](DIRECTIONAL.md)

## Proveniência e reprodução

O run `46899164983` foi executado no commit `8d3042879078ae22a351d510c90d89bc55640ffe`. Os ZIPs pequenos e seus manifestos foram preservados byte a byte. A V.79 verifica os SHA-256 externos, a igualdade dos arquivos extraídos e a ligação entre progressão, plano e checkpoint. A V.78 restaurou e recertificou as matrizes Arb completas. A auditoria V.79 reproduz as premissas analíticas e todas as margens da tabela espectral a partir dos arquivos pequenos. O SHA-256 do ZIP de 815 MB do checkpoint foi consultado como metadado oficial. Os bytes desse ZIP e a montagem integral não foram processados na V.79. [Proveniência](evidence/v78/provenance.json) · [Run V.78](https://github.com/jbarumby/scicalc/actions/runs/46899164983)

A revisão independente de seis arquivos e suas 63 verificações continuam pendentes por falta do pacote de origem. A branch V.77 contém o relatório, o código, os testes e o workflow. Conferimos o hash do ZIP de constantes publicado e reproduzimos byte a byte seus dois JSONs. Os cinco testes públicos da V.77 e os cinco da V.76 passaram em cada modo de Python. A análise do piso direcional usa o argumento publicado na V.77 e os dados autenticados da V.78. [V.77 pública](../NUMERIA_P93V77/README.md) · [Run V.77](https://github.com/jbarumby/scicalc/actions/runs/46774707174) · [Proveniência e lacunas](evidence/v77_public_review.json)

Execute da raiz do repositório.

```bash
python -m pip install -r NUMERIA_P93V40/requirements.txt scipy==1.17.0
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD:$PWD/NUMERIA_P93V76:$PWD/NUMERIA_P93V77"
sha256sum -c NUMERIA_P93V79_POST_CLOSURE/SHA256SUMS
python -m unittest discover -s NUMERIA_P93V79_POST_CLOSURE -t .
python -O -m unittest discover -s NUMERIA_P93V79_POST_CLOSURE -t .
python -m unittest NUMERIA_P93V76.test_stability NUMERIA_P93V77.test_directional
python -O -m unittest NUMERIA_P93V76.test_stability NUMERIA_P93V77.test_directional
python -m NUMERIA_P93V79_POST_CLOSURE.audit --verify NUMERIA_P93V79_POST_CLOSURE/results.json
python -O -m NUMERIA_P93V79_POST_CLOSURE.audit --verify NUMERIA_P93V79_POST_CLOSURE/results.json
```

## Caminho para 19

A ampliação certificada preserva os onze termos até 17. A razão de dilatação que chegaria a 19 é de aproximadamente \(1{,}0393\). O teorema local usa \(h\le10^{-18}\), e o passo efetivamente certificado é da ordem de \(10^{-86}\). Para seguir, o pré-teste V.79 constrói uma largura racional imediatamente acima de \(\log(19)/2\) e refaz as cotas de borda e de concentração para esse alvo. Permanecem abertos a nova tabela espectral de onze termos, a localização do déficit, os erros dirigidos de quadratura e a positividade das duas cabeças nessa largura. [Relatório matemático](PROOF.md)

A positividade obtida cobre as funções de teste da janela finita. A Hipótese de Riemann global permanece em aberto.
