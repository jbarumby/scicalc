# Localização global na janela de 23

A tabela autenticada da V86 tem 37.043 células positivas. As lacunas maiores que 2 separam 5.157 blocos. Excluímos do conjunto ordinário os blocos 68, 175 e 424, com 18, 18 e 17 células. Os limites assinados do operador positivo ordinário são inferiores a 1,891060 na paridade par e 1,891005 na ímpar, com os fatores de Young adaptativos arquivados. Esses limites usam recintos Arb a 192 bits, a correção de fase da V87 e somas racionais de Schur. [Certificado](localization.json) · [Proveniência da tabela](PROVENANCE.md)

Os tetos comuns da tabela abaixo são arredondados para cima. As dimensões contam as direções acrescentadas ao espaço dos primeiros 600 modos em cada paridade. [Certificado](localization.json)

| Tratamento excepcional | Fator de Young | Direções extras, no máximo | Teto de localização |
| --- | ---: | ---: | ---: |
| Média de cada bloco e cruzamento centrado | $13/12$ | 3 | 1,948139 |
| Média de cada bloco e cruzamento centrado | $11/10$ | 3 | 1,925246 |
| Média de cada célula | $41/40$ | 53 | 1,963025 |
| Média de cada célula | $33/32$ | 53 | 1,948983 |
| Médias de partes contíguas | $33/32$ | 47 | 1,957172 |
| Médias de partes contíguas | $25/24$ | 42 | 1,959285 |
| Déficit excepcional sem fator de Young, somente exterior | — | 3 | 1,892265 |

Para as três médias de bloco, a projeção física elimina as imagens adjuntas das três constantes normalizadas. O cruzamento usa a fatoração da projeção e a variância do núcleo centrado no lado excepcional. A comparação de duas componentes limita a norma da compressão. Acrescentar os primeiros 600 modos ao espaço projetado preserva a cota. Para as partes contíguas, a soma de traços de covariância limita o resíduo. A programação dinâmica minimiza essa soma entre as partições contíguas com o mesmo número de partes. A cota exterior sem fator de Young conserva o débito excepcional e requer tratar seu cruzamento com a cabeça. [Demonstração](DIRECTIONAL_PROOF.md)

As cotas certificam o operador positivo de déficit no complemento das direções indicadas. A positividade da cabeça para a tabela grossa é uma condição distinta, com obstruções dirigidas nesta etapa. A aplicação a uma tabela local refinada exige a verificação dos seus próprios débitos e acoplamentos. [Análise da cabeça](DIRECTIONAL_PROOF.md)

## Reprodução

```bash
mkdir -p /tmp/v87-localization
unzip -j NUMERIA_P93V87/evidence/v86-table.zip deficit12.csv spectral.json -d /tmp/v87-localization
export OPENBLAS_NUM_THREADS=1
python -O -m NUMERIA_P93V87.localization /tmp/v87-localization/deficit12.csv \
  /tmp/v87-localization/spectral.json --verify NUMERIA_P93V87/localization.json
python -m unittest -v NUMERIA_P93V87.test_localization
```

O replay confere os hashes dos dois arquivos da V86 e recertifica as cotas locais e os pesos inteiros arquivados. A proposta de autovalores e pesos em ponto flutuante é dispensada na verificação.
