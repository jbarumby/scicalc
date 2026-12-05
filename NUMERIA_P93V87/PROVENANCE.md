# Proveniência do fechamento de 19 e da tabela de 23

| Origem | Artefato | SHA-256 do ZIP |
| --- | ---: | --- |
| V.84, fechamento de 19 | 15849086582 | `44df0244089ce4f4201141834b2af8061d990909ba30593f5c6f0aba2174278e` |
| V.84, montagem final | 15843385015 | `e9b053507239e3e519f11c574df2eb02cf4e552b7b5130789ed9abc044ac11d3` |
| V.86, tabela de déficit com doze termos | 15803842866 | `2e117f8bd71205c6a3d875497f34465630034f918aa5a7031ca0de5a97185553` |

Conferi o SHA-256 e o tamanho de cada ZIP contra a API do GitHub Actions. Os dois ZIPs da V.84 têm seus manifestos internos íntegros. A V.86 publicou seu ZIP de tabela antes do passo que gerava o manifesto. A V.87 fixa o SHA-256 de cada um dos três membros diretamente a partir do ZIP autenticado. [Execução V.84](https://github.com/jbarumby/scicalc/actions/runs/47246461442) · [Execução V.86](https://github.com/jbarumby/scicalc/actions/runs/47254487544) · [Auditoria dos hashes](evidence/provenance.json)

## V.84

O run foi concluído com sucesso. A V.84 certificou os prefixos de 3.250 e 3.450 modos por paridade por complementos de Schur deslocados. A etapa final restaurou o checkpoint de 3.450, checou sua estrutura e recertificou as duas cabeças de posto zero a 512 bits. Verifiquei a igualdade dos hashes da progressão, do registro analítico e do checkpoint em todos os registros que ligam a montagem ao fechamento. Mantive o checkpoint binário 15843185125 no GitHub Actions, onde foi restaurado e recertificado. [Etapa final](https://github.com/jbarumby/scicalc/actions/runs/47246461442/job/145058430755)

Recalculei em frações exatas a cauda \(\mu=2-c-20g-\epsilon_{\rm extra}\), com \(c=71/40\), o controle da norma de eliminação \(\tau\) e o fator \((1+\tau)^{-2}\). As cotas diádicas finais são aproximadamente \(2{,}31713485969\cdot10^{-91}\) no setor par e \(4{,}69475273242\cdot10^{-87}\) no ímpar. A ponte algébrica dá \((1+\tau)^{-2}\min(\mu,\alpha_{\rm par},\alpha_{\rm ímpar})\), que coincide exatamente com a fração do certificado final. Encerrei \(\log 19\) e \(\log 23\) por uma série racional com resto geométrico e conferi \(\log 19<2a<\log 23\). O fechamento abrange a janela racional da V.84. A auditoria da V.87 confere essa cadeia e usa as matrizes certificadas no run de origem. [Certificado e pisos exatos](evidence/provenance.json)

## V.86

A etapa de aritmética de bolas certificou as células listadas e as lacunas de \([4500,21\,000\,000]\) com 128 bits, além da margem analítica acima desse extremo. O SHA-256 `01b61bdcbba51b281ba17b7bd69cc36f2b2ae4bf517ae55a5e6092b1c6847c1d` liga `deficit12.csv` ao resultado espectral. A checagem estrutural independente contou 37.043 células listadas de comprimento \(1/16\), sem sobreposição, e 10.499.215 blocos iniciais nas lacunas, com comprimento máximo 2. O número de folhas das lacunas do replay é 13.880.957, que coincide com a contagem inicial mais as 3.381.742 subdivisões. Essa checagem estrutural usa os limites e o digest registrados no replay Arb para as desigualdades ponto a ponto. A execução parou no passo posterior de localização enriquecida com `ArithmeticError: width and pi premises`. A tabela de déficit certificada já estava publicada nesse momento. [Log da V.86](https://github.com/jbarumby/scicalc/actions/runs/47254487544/job/144778218528)

## Reprodução local

```bash
python -m NUMERIA_P93V87.provenance --verify NUMERIA_P93V87/evidence/provenance.json
python -O -m unittest NUMERIA_P93V87.test_provenance
```
