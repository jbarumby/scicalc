# NUMERIA V186S41 — ANGULAR CORRECTED

A S41 regulariza a equação de Sylvester em operadores limitados,
reintroduz os termos cruzados do Gram de Hankel e certifica
majorantes em ordem de Löwner com Arb. O resto anisotrópico
distingue as direções da cabeça. A perda de elevar ao quadrado
a compressão de $K^*t^{-2}K$ em $Q_{1050}$ é positiva e
de posto um por paridade. As translações truncadas dos primos
preservam paridade na soma simétrica e têm acoplamentos de
grau arbitrariamente alto.

## Pisos certificados de Schur

| Modos de cabeça por paridade com toda a cauda $Q_{1050}$ | Par | Ímpar |
| --- | ---: | ---: |
| 10 | $2^{-58}$ | $2^{-55}$ |
| 11 | $2^{-65}$ | $2^{-55}$ |
| 12 | $2^{-65}$ | $2^{-62}$ |
| 16 | $2^{-85}$ | $2^{-80}$ |

Para os 16 modos, os pisos da forma física após a congruência
são $5{,}9928\cdot10^{-27}$ no par e
$1{,}8650\cdot10^{-25}$ no ímpar.
A montagem Arb fechou a 512 bits após 256 bits deixarem
inconclusivo o contato de borda de 23. As primitivas Legendre
foram avaliadas com precisão adaptativa de até 6144 bits.
Os controles com a cota escalar corrigida e com a cota
geométrica válida da S38 atingiram os mesmos pisos diádicos
na nova montagem, com o mesmo resto arquimediano dirigido.

[Prova angular](NUMERIA_V186S41/PROOF.md) ·
[Prova arquimediana e física](NUMERIA_V186S41/PHYSICAL_PROOF.md) ·
[Certificados](NUMERIA_V186S41/SCHUR_CERTIFICATES.json) ·
[Direções e congruências](NUMERIA_V186S41/CRITICAL_DIRECTIONS.json)

A S37 e a S38 foram autenticadas pelos commits publicados e
reproduzidas em Python normal e com -O. A busca pelos originais
da S39 e da S40 ANGULAR ficou inconclusiva. Os dez modos
são uma reconstrução física independente. K400 continua
identificado como minorante histórico de Schur e a ponte S30
permanece aberta. O corte $N=1050$ foi preservado. A cabeça
completa e os indicadores L2, L3 e RH continuam em aberto.
[Proveniência](NUMERIA_V186S41/SOURCE_AUDIT.md) ·
[Premissas pendentes](NUMERIA_V186S41/OPEN_PREMISES.md)

## Reprodução

Extraia o [ZIP S37 autenticado](https://raw.githubusercontent.com/jbarumby/scicalc/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/NUMERIA_V186S37.zip) em um diretório separado. O verificador
físico autentica todos os arquivos do manifesto S37. Na raiz
deste pacote, use Python 3.12 e python-flint 0.9.0.

    python -m pip install python-flint==0.9.0
    sha256sum -c SHA256SUMS
    bash reproduce.sh /caminho/para/S37-extraida

Para repetir também os programas originais da S37 e da S38,
use audit_dependencies.py com os ZIPs originais e um diretório
temporário. As opções para S30 e S27C estão na documentação
de proveniência. Os arquivos históricos são identificados
por SHA-256 no verificador.
[Log S41](NUMERIA_V186S41/reproduce.log) · [Log S37/S38](NUMERIA_V186S41/dependencies-replay.log)
