# V186-F — Débito das 95 omissões analíticas

A reavaliação racional das 95 omissões GL144 dá limites superiores de **\(1{,}011\times10^{-31}\)** na paridade par e **\(3{,}590\times10^{-32}\)** na ímpar, usando o teto histórico \(\|R\|\le10^{57}\). Cada limite fica estritamente abaixo da reserva anterior de \(2\times10^{-29}\). A certificação usa a geometria e a normalização da cabeça histórica, com o mesmo fator \(R\) que entra no acumulado. O JSON produzido nesta execução registra o teto herdado de \(R\) e o estado da autenticação dos bytes desse fator. [Auditoria V183](../NUMERIA_P93V183/beta.py) · [Auditoria V184](../NUMERIA_P93V184/README.md) · [Proveniência local V186-E](../NUMERIA_P93V186E/README.md)

| Painéis | Faixa | \(\|Q_{600}k\|^2\), par | \(\|Q_{600}k\|^2\), ímpar |
|---|---|---:|---:|
| 0–92 | \([0,480]\) | \(<7{,}354\times10^{-279}\) | \(<7{,}221\times10^{-280}\) |
| 96 | \([512,528]\) | \(<6{,}659\times10^{-204}\) | \(<8{,}023\times10^{-205}\) |
| 97 | \([528,544]\) | \(<8{,}246\times10^{-182}\) | \(<1{,}040\times10^{-182}\) |

As 95 omissões analíticas, as seis omissões localizadas 103–108 e os 248 painéis montados formam uma partição dos 349 painéis. O código reconstrói a ordem e as bandas com aritmética racional e exige o SHA-256 canônico da V123. Em cada painel, os 144 pesos da regra de Gauss–Legendre são positivos e integram constantes exatamente. A soma dos pesos de cada grupo omitido é, portanto, seu comprimento. A cota usa todas as abscissas exatas da regra e dispensa a avaliação individual de seus integrandos. [Vinculação da regra V123](../NUMERIA_P93V185G/bound_rule.py)

## Geometria e colocação do débito

Na paridade \(p\), sejam \(k_{t,0}(x)=\cos(tx)/\sqrt\pi\) e \(k_{t,1}(x)=\sin(tx)/\sqrt\pi\), em \([-a,a]\). A síntese histórica \(A_0\) é isométrica. A síntese nova é \(V=(I-A_0A_0^*)F\), onde \(F\) contém as 50 colunas ortonormais de Legendre seguintes. Como a imagem de \(A_0\) inclui os 600 modos iniciais da paridade, \(Q_{600}V=V\) e \(\|V\|\le1\). Seguem

\[
\|A_0^*k_{t,p}\|\le\|k_{t,p}\|\le\sqrt{2a/\pi}<1,
\qquad \|V^*k_{t,p}\|\le\|Q_{600}k_{t,p}\|.
\]

A primeira desigualdade estrita usa \(2a<2(196/125)<\pi\), verificada por somas alternadas na fórmula de Machin. Pela equação da resposta de Legendre e pela identidade de Parseval,

\[
\|Q_{600}k_{t,p}\|^2=
\frac{2a}{\pi}\sum_{\substack{n\ge1200\\ n\equiv p\ (\mathrm{mod}\ 2)}}(2n+1)j_n(at)^2.
\]

Para um grupo de comprimento \(\ell\), escreva \(M_p^2\) para o limite superior da expressão à direita, uniforme no grupo, e \(r_p\) para o teto de \(\|R\|\). O cálculo usa \(|s-\beta|\le22\) e a estimativa de norma dos produtos externos em cada nó de peso positivo. As parcelas omitidas satisfazem

\[
\|C\|\le22\ell r_p M_p,\qquad
\|D\|\le22\ell M_p^2,\qquad
\left\|\begin{pmatrix}0&C\\C^*&D\end{pmatrix}\right\|\le\|C\|+\|D\|.
\]

A última desigualdade segue da decomposição entre a matriz autoadjunta com blocos cruzados e o bloco diagonal. Somam-se os três grupos separadamente, com os pontos finais 480, 528 e 544. O débito substitui a parcela analítica anterior uma vez nas coordenadas \(\operatorname{diag}(R,I)\), preservando a cabeça antiga e o débito GL144 da integral contínua. [Normalização e identidade dos blocos](../NUMERIA_P93V186/PROOF.md)

## Símbolo, função digama e cauda de Bessel

Para \(x=\Re z>0\), a série da digama subtraída da integral de \((z+u)^{-1}\) dá

\[
|\psi(z)-\log z|\le\int_0^\infty |z+u|^{-2}\,du\le1/x.
\]

Em cada intervalo unitário, a diferença entre a integral da função e seu valor no extremo esquerdo é limitada pela integral do módulo de sua derivada. A série também fornece a monotonicidade de \(\Re\psi(1/4+it/2)\) em \(t\ge0\), pois cada subtraendo real \((k+1/4)/((k+1/4)^2+t^2/4)\) decresce. No extremo inferior, aplica-se a recorrência com 128 deslocamentos a \(\psi(1/4)\). No extremo superior, o argumento deslocado tem módulo menor que 2254 e as partes reais dos termos subtraídos pela recorrência são positivas. As 12 amplitudes primas são majoradas por raízes quadradas racionais por baixo e logaritmos por cima. O cálculo de \(\log x\) usa redução a \([1,2]\) seguida da série positiva de \(2\operatorname{atanh}((x-1)/(x+1))\), com resto geométrico. Isso dá o recinto \([-20{,}408,17{,}615]\) para \(s\) em \([0,4500]\). Os sete coeficientes racionais autenticados pelo SHA-256 da V129 satisfazem \(0<\beta_j<1\). [Série da digama](https://dlmf.nist.gov/5.7) · [Coeficientes V129](../NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json)

Para \(n\ge1200\) e \(Z=(196/125)\times544\) vale \(Z^2<n(n+1)\). A equação diferencial esférica escreve-se \((z^2j_n')'=(n(n+1)-z^2)j_n\). A expansão em zero é positiva à direita e, enquanto \(j_n>0\), a equação força \(z^2j_n'>0\) em \(0<z\le Z\). Logo \(j_n\) permanece positivo e crescente nessa faixa. Para cada grupo podemos avaliar o limite em \(z=(196/125)\,t_{\rm final}\). [Equação de Bessel esférica](https://dlmf.nist.gov/10.47)

Escreva \(j_n(z)=z^n y_n(z)/(2n+1)!!\), com \(y_n(0)=1\). Para \(r=-y_n'/y_n\), a mesma equação implica

\[
r(z)=z^{-2n-2}\int_0^z u^{2n+2}\bigl(1+r(u)^2\bigr)\,du.
\]

O lado direito é positivo. Iterar a desigualdade após inserir cada truncamento positivo dá \(r(z)\ge\sum_{k=0}^9 c_{n,k}z^{2k+1}\), onde

\[
c_{n,0}=\frac{1}{2n+3},\qquad
c_{n,k}=\frac{\sum_{i+j=k-1}c_{n,i}c_{n,j}}{2n+2k+3}.
\]

Ao integrar, \(y_n(z)^2\le e^{-2E_n(z)}\), com \(E_n(z)=\sum_{k=0}^9 c_{n,k}z^{2k+2}/(2k+2)\). Usa-se \(e^{-2E_n}\le2^{-\lfloor2E_n/b\rfloor}\) com \(b=0{,}693148>\log 2\), também certificado pela série de logaritmo. O código calcula um teto por grau de 1200 a 1455 e o arredonda por cima na malha de \(2^{-2048}\). O resto usa os termos sem o fator exponencial. Para \(u_n=(2n+1)(z^n/(2n+1)!!)^2\), as razões \(u_{n+1}/u_n=z^2/((2n+1)(2n+3))\) decrescem. O produto das duas primeiras razões de cada cauda de paridade majora todas as razões de passo dois. As raízes dos limites quadráticos são arredondadas por cima pelo algoritmo inteiro na malha de \(2^{-768}\).

## Reprodução e escopo

```sh
python -m NUMERIA_P93V186F.analytic_omissions --out /tmp/analytic-omissions.json
python -O -m NUMERIA_P93V186F.analytic_omissions --out /tmp/analytic-omissions-O.json
cmp /tmp/analytic-omissions.json /tmp/analytic-omissions-O.json
python -m unittest -v NUMERIA_P93V186F.test_analytic_omissions
```

A saída normal e a otimizada são idênticas. Com `python-flint` disponível, a suíte também encerra 24 valores de Bessel cilíndrica a 2048 bits e confere as somas parciais nas três faixas. Esse teste dirigido é separado da demonstração da série infinita. Os testes de adulteração cobrem os dois hashes de entrada. Para auditar diretamente as normas de \(R\), use `--factor /caminho/v108-reusable-congruence.json.gz`. O arquivo precisa ter o SHA-256 histórico e o esquema e dimensões esperados. O programa soma exatamente os quadrados de todas as entradas triangulares das duas paridades na malha da V142. O arquivo original ficou indisponível nesta reprodução e o caminho de leitura foi testado com uma matriz sintética. [Certificado racional](analytic-omissions.json)

O resultado fecha o débito discreto destas 95 omissões sob as premissas identificadas. Os seis painéis localizados, a quadratura contínua, as parcelas exteriores e o encerramento do operador completo têm verificações próprias. A certificação da travessia e de RH segue pendente.
