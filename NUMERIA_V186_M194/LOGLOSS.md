# Perda logarítmica nas duas direções originais de 1,65

Os polinômios de Legendre definidos pelos vetores de [165-0](165-0.json)
e [165-1](165-1.json), normalizados em $L^2$ e prolongados por zeros em
todos os índices $j\ge1088$, têm forma física **estritamente positiva**.
Os limites inferiores abaixo usam o certificado original do minorante
e um cálculo suplementar em Arb. A conclusão vale apenas para esses
dois polinômios. A minimização sobre as componentes acima do corte
1088 é uma questão distinta.

| Paridade | Primeiro índice | Quociente do minorante, aproximado | Piso físico nesse vetor |
|---|---:|---:|---:|
| Par | 16 | $-2{,}46278\cdot10^{-41}$ | $1{,}0953\cdot10^{-40}$ |
| Ímpar | 18 | $-3{,}69024\cdot10^{-32}$ | $1{,}6382\cdot10^{-31}$ |

## A parcela que se pode repor

Use a decomposição da [auditoria M193, §§ 4–5](../NUMERIA_V186_M193/AUDIT.md)
com $a=33/20$, cabeça $[0,256)$ e bloco baixo $[256,1088)$. Escreva
$v=(x,u)$ para o vetor normalizado, $z=(u,d,o)$ para a cauda e $F_k$
para a inclusão dos primeiros $k$ índices da faixa baixa. O resto
logarítmico positivo $S$ é a diferença entre $\Lambda$ e o minorante
logarítmico de sexta ordem antes da subtração das translações.
A identidade exata de formas é

$$
 S[z]=2\Re\langle z,SF_k t\rangle
       -\langle t,F_k^*SF_k t\rangle+S[z-F_k t].
$$

A montagem retém os dois primeiros termos. A parcela final pode ser
reposta na avaliação física **se** $d=o=0$, pois nesse caso ela é
$S[u-F_k t]$ com o argumento imerso por zeros. As demais desigualdades
mantêm o sentido. Em particular, substituir as bandas superiores por
seu ínfimo e majorar o custo exterior continua válido, inclusive com
as bandas nulas. A recuperação das potências da digama altera outra
parcela. A troca de reserva e o débito misto ficam como no certificado
original. Não há segundo crédito do resto logarítmico.

Defina $D_k=F_k^*SF_k$, $h_k=F_k^*Su$ e

$$
  L_k=\min_t S[u-F_k t]=S[u]-h_k^*D_k^{-1}h_k.
$$

A identidade decorre de completar o quadrado em $t$ e da positividade
de $D_k$ verificada abaixo. Ela vale qualquer que seja a escolha de
testes no certificado. Para a matriz original $N$ com $k=160$ segue

$$
 W_p[(x,u,0,0)]\ \ge\ v^*Nv+L_{160}.
$$

Foi omitida também a reserva física positiva. O campo
`physical_polynomial_lower` usa um extremo inferior dessa soma.
O quociente $v^*Nv$ vem do JSON original autenticado. Sua verificação
aritmética requer a reprodução completa do setor M194.

## Cálculo dirigido

Na faixa baixa, ponha $m=2i+p$, $n=2j+p$. Fora da diagonal a entrada de
$\Lambda$ é $\sqrt{(2m+1)(2n+1)}/(|m-n|(m+n+1))$. Na diagonal é
$[\psi(m+1/2)+\psi(m+3/2)]/2-\log(\pi a)$.
Para formar $S$ o programa adiciona $\frac12\log b_m+\log(2\pi)$
na diagonal e subtrai a correção $Z_6$ calculada em **toda** a faixa
$[256,1088)$. Truncar o resolvente na extremidade dos testes mudaria
as últimas linhas. Somam-se as duas contribuições de cada entrada
fora da diagonal no cálculo de $S[u]$. Basta guardar o quadrado de
ordem 384 e os primeiros 384 coeficientes de $Su$.

Com $\delta=2^{-176}$, a Cholesky com permutação inversa propõe um
fator pontual $B$ na ordem original. A verificação em Arb a 384 bits dá

$$
 \|D_{384}-BB^*-2\delta I\|_\infty < 10^{-99}<\delta.
$$

A norma por linhas domina a espectral de uma matriz hermitiana.
Logo $D_{384}\succeq\delta I$ e o mesmo piso vale por compressão para
os dois prefixos menores. Para qualquer solução pontual proposta $t_0$,
ponha $r=h_k-D_k t_0$ e $q=2\Re(h_k^*t_0)-t_0^*D_kt_0$.
A expansão direta de $r^*D_k^{-1}r$ dá

$$
 q\le h_k^*D_k^{-1}h_k
    = q+r^*D_k^{-1}r
    \le q+\|r\|^2/\delta.
$$

Toda a inclusão usa aritmética de bolas. A resolução aproximada no
ponto médio só escolhe $t_0$. Os extremos diádicos em `isolated_loss`
encerram as perdas da tabela, mostradas aqui com arredondamento.

| $k$ | $L_k$ par | $L_k$ ímpar |
|---:|---:|---:|
| 160 | $1{,}341642\cdot10^{-40}$ | $2{,}007318\cdot10^{-31}$ |
| 320 | $4{,}741757\cdot10^{-41}$ | $7{,}090481\cdot10^{-32}$ |
| 384 | $3{,}533238\cdot10^{-41}$ | $5{,}329731\cdot10^{-32}$ |

## Uma coluna adaptada por vetor

Se $V$ é o vetor inteiro original e $b$ o maior comprimento em bits
dos módulos de $V_j$ para $256+k\le j<1088$, defina
$\beta=\|V\|_2/2^b$, $w=F_k^*u$ e $g=\beta(u-F_kw)$.
Assim a coluna $g$ é diádica e seu suporte começa em $256+k$.
No Gram de $S$ para $[F_k,g]$, o cruzado e a diagonal são

$$
 c=\beta(h_k-D_kw),\qquad
 d=\beta^2(S[u]-2\Re(w^*h_k)+w^*D_kw).
$$

O programa verifica $d-c^*D_k^{-1}c>0$ com outro resíduo dirigido e
confere a interseção do recinto com o de $\beta^2 L_k$, expressão
idêntica por expansão. Como $u=F_kw+g/\beta$, a perda mínima isolada
nesse espaço ampliado é exatamente zero. Cada cálculo usa seu próprio
vetor e o conjunto de $k$ colunas correspondente.

As diferenças em `gain_over_160` e a anulação por uma coluna medem
somente a projeção na forma $S$. O ganho no minorante conjunto depende
também das linhas nas bandas altas, de seus produtos com as translações
e do Gram angular exterior. Nenhuma dessas diferenças se soma ao
quociente de $N$ para certificar uma nova janela.

## Reprodução

Com Python 3.12 e python-flint 0.9.0, execute neste diretório

```sh
python -B -O logloss194.py
```

A saída é JSON. O programa usa as dependências autenticadas de
`replay194.inputs` e verifica os dois SHA-256 de origem. A função
`audit(root)` aceita a pasta dos dois certificados no ambiente da
reprodução M194. Não são necessárias as matrizes completas.
