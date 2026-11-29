# Prova da condição direta da P93-V.55

Use o corte exterior \(N=3150\) por paridade, a meia-largura racional histórica \(a\), \(T=4500\), a localização \(L=600\), o coeficiente \(c=1387/1000\) e Gauss–Legendre de ordem 120. As desigualdades matriciais são na ordem de Loewner. Um prefixo certificado verifica a compressão correspondente da condição suficiente. A conclusão para toda a janela exige as duas cabeças completas e os elos espectrais indicados abaixo.

## Forma de partida e cauda exterior

Para \(\widehat f(t)=\int f(x)e^{itx}\,dx\), use \(dt/(2\pi)\) como medida de frequência. Na paridade \(p\in\{0,1\}\), os graus são \(n=2j+p\), com \(j\) a partir de zero. As funções são

\[
\phi_n(x)=\sqrt{\frac{2n+1}{2a}}P_n(x/a),\qquad
\widehat\phi_n(t)=i^n\sqrt{2a(2n+1)}\,j_n(at).
\]

A segunda igualdade segue da representação integral de \(j_n\) em termos de \(P_n\), obtida por integração por partes na fórmula de Rodrigues. Em uma mesma paridade, o produto de duas transformadas tem fase real \((-1)^{(n-m)/2}\). As duas bandas simétricas dão densidade quadrada \(2a(2n+1)j_n(at)^2/\pi\) na frequência positiva.

Escreva \(P=P_N\), \(Q=I-P\), \(s(t)=\Psi_9(t)-2\), \(K_T=\mathcal F_a^*m_{s\mathbf 1_{[-T,T]}}\mathcal F_a\) e \(\Pi=2(-1)^pvv^*\), onde \(v_j=\langle\phi_{2j+p},e^{x/2}\rangle\). A localização usa Young para cada Gram positiva do déficit. Os multiplicadores \(k_i\) dão a penalidade \(B\) nos primeiros \(600\) modos e \(k_i/(k_i-1)\) no complemento. O teste de Schur com pesos positivos da V.48 limita o segundo bloco por \(cI\) mediante produtos inteiros exatos. A V.40 verifica o déficit acima de \(T\) nas células tabuladas e suas lacunas. Binet fornece o sinal exigido acima da faixa tabulada.

A largura satisfaz \(\log16<2a<\log17\). O deslocamento novo tem peso \(\kappa=\log 2/4\) e suas interações ficam nas duas faixas de borda de comprimento \(\delta=2a-\log16\). Young com parâmetro \(\eta=8/15\) separa as frequências \(|t|\le\Omega\) e \(|t|>\Omega\), com \(\Omega=1600000\). O replay de Binet absorve a perda da parte alta. Para a parte baixa \(g\), Parseval dá \(\|g'\|_\infty^2\le\Omega^3\|f\|^2/(3\pi)\). As duas avaliações de borda são equivalentes em módulo em cada paridade. Integrar a estimativa nas faixas de borda dá a dedução

\[
4\kappa(1+\eta)\delta\,ee^*
 +\frac{4\kappa(1+\eta)\delta^3\Omega^3}{9\pi}I,
\qquad e(x)=\frac{\sin(\Omega(a-x))}{\pi(a-x)}.
\]

O replay dirigido majora seus coeficientes por \(\gamma_*=13/10^{76}\) e \(\varepsilon\), respectivamente. Sob essas premissas, a forma de Weil da janela é maior ou igual a

\[
M=2I+K_T+\Pi-B-c(I-P_{600})-\varepsilon I-\gamma_*ee^* .
\]

Para \(D=QMQ\), a penalidade \(B\) tem compressão nula. Em \([0,1600]\) usa-se \(s\ge-18\), e em \([1600,T]\) o replay V.38 valida o déficit dirigido e suas lacunas. A V.48 integra a perda contra a densidade de todo o complemento infinito. A perda resultante no corte 3150 é \(\ell<7\cdot10^{-12}\). Os polos, a borda e o resto escalar ficam no orçamento adicional \(10^{-64}\), com \(\|e\|^2\le\Omega/\pi<600000\). Logo

\[
D\succeq\mu I,\qquad
\mu=\frac{61299999999}{10^{11}}=0{,}61299999999,
\qquad 2-c-\ell-10^{-64}>\mu.
\]

A prova do piso usa todos os graus excluídos. A V.49 omite a dedução de acoplamento associada ao corte intermediário 3309 e fica coberta pelo orçamento anterior de perdas. A transferência direta mantém a cota de borda por \(\gamma_*\).

## Blocos cruzados e contribuição de posto baixo

Decomponha \(C=PMQ\) nos sete blocos espectrais V.46, no polo e na borda. As deduções localizadas e escalares têm bloco cruzado nulo. Para pesos positivos \(w_\nu\) com soma \(1\), Cauchy–Schwarz em \(\|\sum_\nu C_\nu^*u\|^2\) dá
\[
CC^*\preceq\sum_\nu C_\nu C_\nu^*/w_\nu.
\]
Em uma banda simétrica \(J\), sejam \(F_{P,J}\), \(F_{Q,J}\) as restrições da transformada. Se \(F_{Q,J}F_{Q,J}^*\preceq g_J I\), então
\[
C_J C_J^*\preceq g_J F_{P,J}^*m_{s^2}F_{P,J}.
\]
As primeiras seis bandas usam as cotas uniformes V.47/V.49. O resto de Taylor de \(e^{x/2}\) após grau \(2N-1\) dá \(\|Qv\|^2<15/((2N)!)^2\) e \(\|v\|^2<9\). Consequentemente \(\|P\Pi Q\|\le48/(2N)!\). Para \(u=Pe\), o produto do bloco de borda com seu adjunto é majorado por \(\gamma_*^2\cdot600000\,uu^*\).

A banda exterior \([4250,4500]\) tem os pesos internos V.52. A união \(J_*=[4480,4500]\) dos dois painéis finais recebe \(p_*=0{,}18+0{,}81=0{,}99\). Os outros pesos internos somam \(0{,}01\). A desigualdade ponderada é aplicada depois de agrupar os dois últimos painéis. O bloco integral sobre \(J_*\) inclui os acoplamentos entre os dois painéis.

Para \(r=0,4,8,16,32\), escreva \(Q=E_r+Q_{N+r}\), onde \(E_r\) contém os primeiros \(r\) modos de \(Q\). Seja \(C_r=C_{J_*}E_r\) escrito pelas suas \(r\) colunas. Então
\[
C_{J_*}C_{J_*}^*=C_rC_r^*+
(C_{J_*}Q_{N+r})(C_{J_*}Q_{N+r})^*.
\]
O produto cruzado entre as duas parcelas se anula por \(E_rQ_{N+r}=0\). O primeiro produto é incluído em sua totalidade e o segundo usa \(g_{N+r,J_*}\). Os demais agrupamentos mantêm todos os termos mistos mediante Cauchy–Schwarz ponderada.

Em cada painel, a corda \(q_j(s)=(l_j+u_j)s-l_ju_j\) satisfaz \(q_j(s)-s^2=(u_j-s)(s-l_j)\ge0\) para \(l_j\le s\le u_j\). Na primeira faixa curta valem as cotas uniformes V.51. Integrar cada corda preserva a ordem de Loewner e o sinal de sua parcela linear. As cotas GL das partes assinadas são ponderadas pelos módulos dos coeficientes. Descontar os majorantes na cabeça dá \(H_r-wC_rC_r^*\), com
\[
w=\frac1{\mu w_{\rm última}p_*}.
\]
A matriz \(H_r\) inclui todas as outras deduções. Em \(r=0\) a condição é \(H_0\succ0\). Postos diferentes têm débitos explícitos e residuais diferentes. Uma comparação de traços residuais sozinha mede uma parcela da condição.

## Recinto Bessel e resto infinito

Para \(n=2(N+r)\), \(0<x\le X=A_+R\), \(A_-<a<A_+\), escolha \(0<q<1\) com \(X<n\) e \((2n+3)/X-q\ge1/q\). A diferença entre \(j_m(x)/(x^m/(2m+1)!!)\) e \(1\) é limitada em módulo por \(\exp(x^2/[2(2m+3)])-1\), pela série. Para cada \(x\) fixo, \(j_m(x)>0\) eventualmente e \(j_{m+1}/j_m\to0\). A recorrência
\[
\frac{j_{m+1}(x)}{j_m(x)}=
\frac1{(2m+3)/x-j_{m+2}(x)/j_{m+1}(x)}
\]
propaga \(0<j_{m+1}/j_m\le q\) por indução regressiva até \(m=n\). Isso vale em todo \(0<x\le X\). A densidade ímpar é majorada termo a termo pela par quando \((2n+3)q^2/(2n+1)<1\), pois a razão de normalização decresce com o grau. A soma par tem fator exato
\[
\sum_{k\ge0}(2n+1+4k)q^{4k}
=\frac{2n+1}{1-q^4}+\frac{4q^4}{(1-q^4)^2}.
\]
Além disso \(j'_n(x)/j_n(x)=n/x-j_{n+1}(x)/j_n(x)\ge n/X-q\). Segue
\(j_n(at)^2\le j_n(X)^2\exp[-2A_-(n/X-q)(R-t)]\).
Para \(J_*=[L_*,R]\) o fator integrado é no máximo
\(\min(R-L_*,[2A_-(n/X-q)]^{-1})\). Multiplicar por \(2A_+/\pi_-\), pelo fator de soma e pelo quadrado da cota de \(j_n(X)\) majora o traço e a norma de concentração.

O avaliador dirigido usa
\[
j_n(X)=\frac{X^n}{(2n+1)!!}
\sum_{k\ge0}\frac{(-1)^kX^{2k}}
{2^k k!\prod_{h=1}^k(2n+2h+1)} .
\]
Cada multiplicação e cada termo é encerrado por inteiros com \(16384\) bits fracionários. Quando a razão dos próximos termos é inferior a \(1/2\), as razões seguintes são menores e o resto alternado fica no módulo do primeiro termo omitido. O produto final arredonda para cima a 128 bits fracionários.

Na montagem em nós de quadratura, a recorrência oscilatória em um ponto real exato usa \((u,v)\mapsto (bu-v,u)\), \(b=(2n+1)/x\). Essa aplicação preserva \((u^2+v^2-buv)/(1+b/2)\). A forma decresce quando \(b\) cresce, pela decomposição nas direções \(u-v\) e \(u+v\). Enquanto \(n<\lfloor x\rfloor\), a norma domina \(\sqrt{1-b/2}\,|u|\), com \(1-b/2\ge1/(2x)\). A soma dos raios locais propagada nessa norma encerra o erro. Acima da transição, a fração contínua propagada a partir de \([0,1]\) encerra as razões. Para \(k\ge \lceil2x\rceil\), sua derivada tem módulo no máximo \(1/9\). Uma avaliação independente por \(J_{n+1/2}\) a 8192 bits encontrou interseção nos seis testes com \(x=6195{,}5\) ou \(6238\) e graus na transição, 6300 e 6363. A mesma avaliação confirmou o sentido da cota dirigida no extremo de \(J_*\) para os cinco postos.

| Posto \(r\) | \(q\) | Cota superior do traço residual em \(J_*\) |
| ---: | ---: | ---: |
| 0 | \(87/100\) | \(2{,}478140\cdot10^{-8}\) |
| 4 | \(87/100\) | \(2{,}263124\cdot10^{-9}\) |
| 8 | \(86/100\) | \(1{,}597659\cdot10^{-10}\) |
| 16 | \(84/100\) | \(5{,}679375\cdot10^{-13}\) |
| 32 | \(83/100\) | \(2{,}673093\cdot10^{-18}\) |

## Erro analítico de GL120

O prolongamento holomorfo do produto espectral é \(\widehat\phi_n(z)\widehat\phi_m(-z)\). Cada fator tem módulo no máximo \(\sqrt{2a}\exp(a|\Im z|)\). Nas elipses de Bernstein de parâmetro 4 dos painéis de comprimento \(1/4\), \(|\Im z|\le15/64\) e as digamas têm argumento com parte real ao menos \(17/128\). Para \(\Re w>0\), Binet dá
\[
|\psi(w)|\le|\log w|+\frac1{2\Re w}+\frac1{12(\Re w)^2}
\]
por \(|w^2+u^2|\ge(\Re w)^2\) e \(\int_0^\infty u/(e^{2\pi u}-1)\,du=1/24\). Nas elipses dos painéis de comprimento até 16, \(|\Im z|\le15\) e \(\Re z\ge7\). Um deslocamento de 8 nas digamas dá parte real ao menos \(3/4\), com custo de recorrência até \(16/7\). As cotas 13 e 14 para a digama, a massa das amplitudes primas menor que 10 e o maior deslocamento \(\log13\) dão envoltórias \(10^4\) e \(10^{41}\) do integrando.

Os coeficientes de Chebyshev são limitados por \(2M_J4^{-k}\) quando o integrando tem módulo até \(M_J\) na elipse. O resto após grau \(239\) é no máximo \((8/3)M_J4^{-240}\). A quadratura usa pesos positivos com massa \(|J|\), igual à massa da integral exata. A exatidão até grau 239 dá o erro por entrada \((16/3)|J|M_J4^{-240}\). As colunas explícitas usam os dois painéis completos e recebem a soma dos erros. As operações, nós e pesos ficam encerrados em Arb. A representação integral com \(P_n\) dá \(|j'_n(x)|\le1/2\) para a incerteza do argumento real.

## Complemento reduzido e condições de conclusão

Para o bloco finito \(H=H_r\), proponha \(R\) triangular diádica invertível e verifique \(G=R^*HR\succeq\alpha I\), \(\alpha>0\), por Gershgorin dirigido. Com \(F=R^*C_r\), escolha uma proposta diádica \(X\) e calcule \(E=F-GX\). Expandir \(F=GX+E\) dá
\[
 F^*G^{-1}F
 =X^*F+F^*X-X^*GX+E^*G^{-1}E
 \preceq X^*F+F^*X-X^*GX+\alpha^{-1}E^*E=:U.
\]
A proposta usa pontos médios. Todas as desigualdades verificam os recintos dirigidos dos produtos e do resíduo, incluindo os termos mistos. O complemento de Schur de
\(\begin{pmatrix}H&C_r\\ C_r^*& I_r/w\end{pmatrix}\)
mostra que \(I_r-wU\succ0\) certifica \(H-wC_rC_r^*\succ0\). Em posto 16, o teste dessa matriz tem dimensão 16. Um recinto inconclusivo conserva o diagnóstico da condição suficiente.

Um piso comparável em coordenadas originais é \(H\succeq \alpha I/\|R\|_F^2\). Se \(I_r-wU\succeq\beta I_r\) com \(0<\beta\le1\), os valores singulares de \(H^{-1/2}C_r\) dão \(H-wC_rC_r^*\succeq\beta H\). Use \(\beta=1\) para posto zero.

### Ampliação com o piso do prefixo anterior

Em posto zero, escreva a cabeça ampliada como \(H'=\begin{pmatrix}A&B\\B^*&D\end{pmatrix}\). Os blocos antigos são preservados na montagem. Se o certificado autenticado do prefixo dá \(A\succeq\alpha I\), tome \(h=\alpha/2\) e \(A_h=A-hI\succeq(\alpha-h)I\). Para uma proposta diádica \(X\), calcule em Arb o resíduo \(E=B-A_hX\). A mesma identidade residual dá
\[
 D-hI-B^*A_h^{-1}B
 \succeq D-hI-X^*B-E^*X-\frac{E^*E}{\alpha-h}.
\]
O membro direito é simétrico porque \(E=B-A_hX\). Quando a congruência intervalar do bloco menor fornece um piso positivo, obtemos \(H'\succeq hI\). De 2.250 para 2.500 a congruência é de ordem 250. A proposta ainda requer uma resolução com a cabeça antiga. Em caso inconclusivo, a execução preserva o diagnóstico e tenta a congruência da cabeça ampliada.

### Transferência exata da V.49 em posto zero

A V.49 usa um coeficiente uniforme \(b_{49}>0\) no débito de concentração da banda \([4250,4500]\). O programa `transfer_rank0.py` reproduz os parâmetros racionais da V.49, verifica que os demais débitos coincidem e testa, em cada painel \(J_j\), a desigualdade racional \(0\le b_jq_j(s)\le b_{49}\) para \(l_j\le s\le u_j\). Basta testar os dois extremos porque \(q_j\) é afim. Para qualquer vetor finito \(v\), a diferença entre o débito antigo e o novo tem forma quadrática \(\sum_j\int_{J_j}(b_{49}-b_jq_j(s))|F_{P,J_j}v|^2\,dt\ge0\), com o mesmo fator de simetria para as frequências negativas. Portanto \(H_{55,0}\succeq H_{49}\) e todo prefixo da cabeça V.49 certificado no corte exterior 3150 é também positivo na V.55 em posto zero. A implicação usa a banda final em posto zero e os certificados matriciais históricos verificados pelos hashes.

Para o bloco infinito, \(CC^*/\mu\) majora \(CD^{-1}C^*\). Se as duas matrizes suficientes completas de ordem 3150 forem positivas, completar o quadrado com \(D\succ0\) verifica \(M\succ0\) nas duas paridades e a forma de Weil na janela racional. Isso verifica o cruzamento de \(16=2^4\) nessa janela sob as premissas descritas. O critério global de Weil exige um argumento para a classe completa das funções de teste.

Na retomada, a restauração deve incluir os intervalos gravados, com a simetria e a ordem dos modos preservadas. O manifesto liga a identidade dos bytes e os metadados do cálculo. A validade matemática exige inclusão dos recintos e o teste dirigido das desigualdades.
