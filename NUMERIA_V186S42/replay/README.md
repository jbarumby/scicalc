# NUMERIA V186S42 — Progressão física e geometria histórica

A S42 certifica até 32 modos de cabeça **por paridade** acoplados a
toda a cauda infinita de $Q_{1050}$, com a mesma janela racional
da S41. O verificador mantém os sinais dos termos espaciais e
arquimedianos e monta as correlações de contato por convolução
inteira. Cada piso é verificado por Cholesky intervalar deslocada.

| Modos por paridade | Piso de Schur par | Piso de Schur ímpar |
| --- | ---: | ---: |
| 16 | $2^{-85}$ | $2^{-80}$ |
| 20 | $2^{-101}$ | $2^{-96}$ |
| 24 | $2^{-116}$ | $2^{-111}$ |
| 28 | $2^{-133}$ | $2^{-125}$ |
| 32 | $2^{-148}$ | $2^{-138}$ |

Para 32 modos, os pisos na métrica física são
$2{,}8691\cdot10^{-46}$ e $2{,}9084\cdot10^{-43}$.
Os pré-condicionadores diádicos de ordens 32 também passaram
em Gershgorin dirigido. As duas execuções Arb produziram
o mesmo certificado byte a byte. Quatro testes independentes
passaram em Python normal e otimizado.
[Prova](NUMERIA_V186S42/PROOF.md) · [Pisos e testemunhos diádicos](NUMERIA_V186S42/SCHUR_PROGRESS.json)

Recuperei o J3600 e verifiquei que 9.600 recintos de seu prefixo,
já na mesma escala diádica, estão contidos nos recintos J400
portáteis S27C. Os hashes dos nós e do Gram coincidem com os
da preparação V97. Isso autentica a ligação geométrica. A
identidade de operador da S30 continua em aberto, e $K400$
é um minorante histórico de Schur. Os indicadores L2, L3 e RH
permanecem falsos. A próxima obstrução física é certificar
as 1018 direções restantes da cabeça em cada paridade, sem
duplicar os débitos entre blocos.
[Auditoria histórica](NUMERIA_V186S42/HISTORICAL_BRIDGE.md) · [Resultados](NUMERIA_V186S42/RESULTS.json)

## Reprodução

Extraia o [ZIP da S37](https://raw.githubusercontent.com/jbarumby/scicalc/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/NUMERIA_V186S37.zip)
e o [ZIP da S41](https://raw.githubusercontent.com/jbarumby/scicalc/b4a40e0668c76b93ca82349c0ff4ed1da9c7ed38/NUMERIA_V186S41/NUMERIA_V186S41.zip)
em diretórios separados. O verificador autentica os manifestos
e seus membros. Na raiz extraída da S42, use Python 3.12
com python-flint 0.9.0.

    python -m pip install python-flint==0.9.0
    sha256sum -c SHA256SUMS
    bash reproduce.sh /caminho/S37 /caminho/S41

Para o cotejo J400, acrescente dois argumentos, com caminhos
absolutos para J3600.zip e NUMERIA_V186S27C.zip. Os hashes
dos arquivos grandes estão fixados no script e no JSON publicado.
