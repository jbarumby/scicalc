# NUMERIA V186S37 — Operador físico e Schur infinito

O corte Legendre continua em $N=1050$ por paridade, na largura
racional histórica. A montagem analítica de $H,C,T$ e as sondas Arb
usam a mesma forma de Weil. A certificação do complemento infinito
fechou para os subespaços formados por um prefixo baixo da cabeça
e **toda** a cauda $Q_{1050}$.

| Resultado | Par | Ímpar |
| --- | ---: | ---: |
| Piso rigoroso de $T$ em toda a cauda $Q_{1050}$ | 0,65752 | 0,65799 |
| Modos da cabeça acoplados à cauda e certificados | 5 | 6 |
| Piso do complemento de Schur correspondente | $2^{-33}$ | $2^{-32}$ |
| Piso da forma no subespaço certificado após congruência | $6{,}3602\cdot10^{-11}$ | $1{,}0880\cdot10^{-10}$ |

O prefixo de oito modos da cabeça, isolado, passou em Cholesky dirigida
nas duas paridades. Com a cauda, o prefixo seguinte ao certificado
ficou inconclusivo nos orçamentos testados. O teste independente de
peso em frequência também certificou o Schur escalar para o modo
par de grau 2. O limite inferior para o modo ímpar de grau 3 ficou
inconclusivo nessa rota, e o mesmo modo já integra o certificado
matricial por Parseval.
[Prova da forma e do Schur](NUMERIA_V186S37/PROOF.md) ·
[Pisos da congruência](NUMERIA_V186S37/evidence/EXTENDED_CONGRUENCE.json) ·
[Controle escalar em frequência](NUMERIA_V186S37/evidence/WEIGHTED_FREQUENCY.json)

A auditoria S30 reproduziu a regra GL144, verificou os sete
coeficientes beta com recintos MPFR de origem e autenticou os quatro
membros NMRD1 das somas brutas S27C. A aplicação histórica integral
da regra às matrizes e sua vinculação ao minorante físico continuam
pendentes. Os originais da S36 seguem sem autenticação. A separação
de paridades e os pesos afins foram incorporados por controle
independente e fórmula exata. A rota física inclui 23 por translação
uma vez. O cap $49/25$ permanece vinculado à projeção localizada.
[Auditoria S30](NUMERIA_V186S37/HISTORY.md) ·
[Inventário de premissas](NUMERIA_V186S37/OPEN_PREMISES.md) ·
[Controles de paridade e pesos](AUDIT_REPLAY_FULL/S36_COMPARISON.md)

## Reprodução

Execute na raiz extraída com Python 3.12 e python-flint 0.9.0.

    python -m pip install python-flint==0.9.0
    sha256sum -c SHA256SUMS
    bash NUMERIA_V186S37/reproduce.sh python

Para repetir também a autenticação do ZIP S27C_DADOS, passe seu
caminho absoluto como o segundo argumento do script. O replay
executa os verificadores em Python normal e otimizado e compara
os JSONs de ponta a ponta. Os recintos Arb são exportados como
extremos diádicos, com escalonamento de precisão nos cálculos de
Bessel e nas convoluções de alto grau. Os logs preservam a
execução com os dados históricos disponíveis.

`L2_certified=false`, `L3_certified=false` e `RH_certified=false`.

[Ledger](NUMERIA_V186S37/RESULTS.json) · [Logs](NUMERIA_V186S37/logs/)
