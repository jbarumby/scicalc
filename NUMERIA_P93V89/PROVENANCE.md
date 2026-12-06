# Proveniência das matrizes de momentos da V.88

O run 47467087330 do commit `dcdf0be7fed23385cd7c60e50583be86f23b7e55` terminou com sucesso. O artefato 15909734347 tem 94.588 bytes e SHA-256 `27c4071215ac4f4ba4a3b9883ecf0506e1da55f4031af7071aad6667a8657747`. O verificador confere esses metadados, a lista de membros e o manifesto interno completo. `gram.json` vincula os dados à tabela autenticada da V.86 pelo SHA-256 `01b61bdcbba51b281ba17b7bd69cc36f2b2ae4bf517ae55a5e6092b1c6847c1d`. [Execução V.88](https://github.com/jbarumby/scicalc/actions/runs/47467087330) · [ZIP original](evidence/v88.zip)

Em cada paridade, a V.88 usou os momentos de graus 0 a 3 dos blocos 68, 175 e 424, com 40 nós racionais por bloco. O ZIP contém as quatro matrizes de Gram projetadas de ordem 12, com extremos diádicos dirigidos. A V.89 verificou cada piso pelo complemento de Schur de \(G-\alpha I\), usando o piso diádico \(\alpha\) do arquivo e Arb a 768 bits. Em cada passo, o pivô é estritamente positivo e a atualização intervalar contém a atualização da matriz exata. Essas duas propriedades implicam \(G\succ\alpha I\) para qualquer matriz simétrica incluída no recinto publicado. A auditoria usa os recintos arquivados. A reconstrução das entradas pertence à execução V.88. [Verificador](provenance.py)

| Paridade | Modos de Legendre removidos | Piso dirigido da Gram | Menor pivô dirigido de \(G-\alpha I\) |
| --- | ---: | ---: | ---: |
| Par | 600 | \(8{,}8082143453\cdot10^{-10}\) | \(9{,}8232580748\cdot10^{-10}\) |
| Par | 3.675 | \(1{,}6108072852\cdot10^{-11}\) | \(1{,}2657083326\cdot10^{-12}\) |
| Ímpar | 600 | \(8{,}8113531484\cdot10^{-10}\) | \(9{,}8266999451\cdot10^{-10}\) |
| Ímpar | 3.675 | \(1{,}5995934316\cdot10^{-11}\) | \(1{,}2469981783\cdot10^{-12}\) |

Os números da tabela aproximam os diádicos exatos no certificado. Os pisos das Grams brutas, sem projeção, foram autenticados pelo manifesto. O ZIP fornece os recintos das quatro Grams projetadas para repetição independente. O limite ordinário de aproximadamente 58,62 é o majorante de segurança adotado na V.88 para os acoplamentos preliminares. O certificado se restringe aos espaços de momentos. A cabeça inteira e o cruzamento de 23 exigem os acoplamentos completos. [Pisos exatos e hashes](evidence/v88-provenance.json)

```bash
python -m NUMERIA_P93V89.provenance --verify NUMERIA_P93V89/evidence/v88-provenance.json
python -m unittest NUMERIA_P93V89.test_provenance
python -O -m unittest NUMERIA_P93V89.test_provenance
```
