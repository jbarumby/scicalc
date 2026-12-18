# NUMERIA V186S38 — Correção residual do Schur físico

A S38 certifica os pilotos de **seis modos pares e sete ímpares**
acoplados a toda a cauda infinita, mantendo o corte $N=1050$.
Os pisos de Schur são $2^{-39}$ e $2^{-40}$.
O ensaio de Galerkin tem posto dois e amortecimento unitário
nos dois setores. A congruência dá pisos físicos de
$9{,}3253\cdot10^{-13}$ e $4{,}0510\cdot10^{-13}$ nos
respectivos subespaços certificados.

Os dois refinamentos decisivos foram retirar o termo exato
$-1/(24t^2)$ da digama e manter as direções de baixo posto do
núcleo logarítmico na cota de Gram. O controle com $X=0$
alcançou os mesmos pisos. Cada refinamento isolado ficou
inconclusivo nos controles executados. Os pivôs negativos
históricos pertencem aos minorantes testados.

A ponte S30 continua aberta. Foram autenticados os quatro
membros NMRD1, verificados cruzados históricos que excluem
zero e recalculados pisos para $G_{400}$. A matriz $K400$
é um minorante histórico de Schur. Os modos de cabeça física
além dos pilotos continuam em aberto. Os indicadores L2,
L3 e RH permanecem falsos.

[Prova](NUMERIA_V186S38/PROOF.md) · [Recintos e ensaio](NUMERIA_V186S38/RESIDUAL.json) · [Controle X=0](NUMERIA_V186S38/ZERO_X.json) · [Comparação](NUMERIA_V186S38/COMPARISON.json) · [Ponte histórica e insumos pendentes](NUMERIA_V186S38/HISTORICAL_BRIDGE.md)

## Reprodução

Extraia o [ZIP S37 do commit publicado](https://raw.githubusercontent.com/jbarumby/scicalc/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/NUMERIA_V186S37.zip) para um diretório separado. O SHA‑256 do ZIP S37 é
a083b0aa7712dd3849b4b20d53207a5f6ea23774a33838700ba2298ab72faa49.
O script S38 autentica o manifesto da S37 e cada arquivo
referenciado. A execução integral da S37 consta no log.

Na raiz deste pacote, use Python 3.12 com python-flint 0.9.0.

    sha256sum -c SHA256SUMS
    bash reproduce.sh /caminho/para/s37-extraida

Para incluir a auditoria histórica, acrescente três caminhos
absolutos na ordem descrita em HISTORICAL_BRIDGE.md.
Os artefatos históricos maiores são entradas externas com
hash fixado no verificador.

[Log S37](NUMERIA_V186S38/s37-replay.log) · [Log S38](NUMERIA_V186S38/reproduce.log)
