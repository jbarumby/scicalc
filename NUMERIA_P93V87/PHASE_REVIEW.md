# Verificação independente da cobertura V86 e do orçamento de fase

A entrada é o artefato V86 da execução GitHub Actions 47254487544, obtido no estágio da tabela. A execução posterior de localização parou na validação da largura do núcleo. A tabela, o relatório intervalar e o registro da proposta têm identidades individuais no registro de proveniência V87. [Execução V86](https://github.com/jbarumby/scicalc/actions/runs/47254487544) · [Proveniência V87](evidence/provenance.json)

## Cobertura do certificado importado

A verificação independente leu as 37.043 linhas da tabela original e conferiu o SHA-256 com o JSON. Cada linha descreve uma célula positiva em unidades de $1/16$, com extremidades consecutivas e interiores disjuntos entre linhas. As células listadas formam 5.213 componentes contíguas. O último extremo listado é $206797455/16$, dentro da faixa $[4500,21\,000\,000]$.

Para cada lacuna de comprimento inteiro $g$ em unidades de $1/16$, o código oficial inicia $\lceil g/32\rceil$ pedaços com débito zero. Somar essas contagens a partir do CSV dá 10.499.215 pedaços omitidos iniciais. Com 37.043 células listadas e 3.381.742 bisseções registradas, o certificado deve ter 13.918.000 folhas. É a soma exata de 13.880.957 folhas omitidas e 37.043 listadas. As menores margens diádicas do relatório são aproximadamente $4{,}7539\times10^{-8}$, $9{,}9998\times10^{-6}$ e $0{,}00650193$, respectivamente nas folhas omitidas, nas folhas listadas e na cauda de Binet. As menores margens e o SHA-256 agregado das folhas provêm da execução oficial. [Código da V86](https://github.com/jbarumby/scicalc/blob/0aff556b5a78f396fd1c97df94d4b50328bbdd75/NUMERIA_P93V86/replay.py)

A checagem pontual independente em Arb/Acb a 256 bits verificou 34 células listadas e 35 células omitidas, com margens estritamente positivas. A amostra listada contém cada 1103ª linha, começando na primeira. Para a outra amostra, entre pares consecutivos de células listadas com lacuna maior que quatro unidades, selecione uma lacuna a cada 153, começando na primeira, e tome a célula de largura $1/16$ cujo extremo esquerdo é o ponto médio arredondado para baixo na malha. A checagem usou Acb para avaliar a digama no extremo esquerdo e monotonicidade para estender sua cota. A soma de cossenos recebeu uma cota de Taylor a partir do centro, com erro de segunda derivada no máximo $\tfrac12 r^2\sum_q b_q(\log q)^2$, para o raio $r$ da célula e a amplitude $b_q=2\log p/\sqrt q$. A cobertura de toda a faixa continua apoiada no certificado oficial importado.

## Teto independente para os inteiros de fase

A redução de fase usa $S=2^{36}$ e argumentos $x\in[d,d+2]/16$. Para $0<a\le196/125$, células até $M=21\,000\,000\cdot16$ e $1\le d\le2M$, tome $A=\lfloor aS/32\rfloor$, $e_A=\lceil aS/32\rceil-A$ e $P=\lfloor\pi S\rfloor$. A partir dos extremos dirigidos de $\pi S$, o erro dessa última constante é no máximo $e_P=1$. Os seguintes tetos foram recalculados independentemente para toda a faixa, inclusive a região omitida. [Derivação do núcleo](PHASE.md)

| Quantidade | Teto ou valor inteiro |
| --- | ---: |
| $A+e_A$ | 3.367.254.361 |
| $P$ | 215.888.603.272 |
| $2d+2$ | 1.344.000.002 |
| $(2d+2)A$ | 4.525.589.867.918.508.722 |
| Volta inteira escolhida | 20.962.616 |
| Resíduo com todos os erros, em escala $S$ | 116.043.772.976 |

O teto da fase inteira fica abaixo de $2^{62}$, a fase usada para escolher uma volta acrescenta no máximo $\lfloor P/2\rfloor$, e a quantização do resíduo acrescenta no máximo $2^{26}-1$. As demais operações estão cobertas pelas guardas de produto e de soma, pois cada somando do quadrado de Hilbert–Schmidt é não negativo. A verificação da fase V87 passou nos quatro testes em execução normal e com otimização Python.
