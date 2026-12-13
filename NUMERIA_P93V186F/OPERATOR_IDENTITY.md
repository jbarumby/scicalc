# Identidade da forma suficiente no corte 650

Fixe a largura racional da V97 e uma das paridades. Denote por $A_0$ a síntese ortonormal da cabeça V97 de 612 direções. Sua imagem é a soma dos 600 modos de Legendre e dos 12 momentos $U_{600}$. Escreva $P=A_0A_0^*$ e $Q=I-P$. Para as 50 colunas ortonormais de Legendre seguintes, reunidas em $F$, use $V=QF$ e $J=F^*U_{600}$. Então $A_0^*V=0$ e $G=V^*V=I-JJ^*$. A métrica física é $\operatorname{diag}(R^*R,G)$ nas coordenadas da V182. A positividade de $G$ depende do recinto de $J$ na mesma geometria. O espaço de 662 direções é a imagem de $[A_0,V]$, igual à imagem de $[A_0,F]$. A localização física permanece $P$. [Geometria V183](../NUMERIA_P93V183/NONQUADRATURE.md)

## Localização ordinária e excepcional

Sejam $D_i\succeq0$ os operadores de déficit ordinário, $D_X\succeq0$ o déficit excepcional e $k_i>1$ os fatores ordinários. Defina $O=\sum_i k_iD_i$ e $Y=\sum_i k_i/(k_i-1)D_i$. A desigualdade de Young, aplicada a $D_i^{1/2}Pf$ e $D_i^{1/2}Qf$, dá

$$
\sum_i D_i\preceq POP+QYQ.
$$

Para o excepcional, a desigualdade $2\Re\langle Q D_X P f,Q f\rangle\le\eta^{-1}\|Q D_X P f\|^2+\eta\|Qf\|^2$ dá

$$
D_X\preceq PD_XP+\eta^{-1}PD_XQD_XP+QD_XQ+\eta Q.
$$

O teto da V87 na paridade $p$ tem a forma $Q(Y+D_X)Q\preceq(c_p-\eta)Q$. Portanto o déficit total é majorado por

$$
P(O+D_X+\eta^{-1}D_XQD_X)P+c_p Q.
$$

O coeficiente $c_p$ já contém $\eta$. A primeira parcela e a perda GL24 ordinária localizada contribuem somente para a cabeça antiga, pois $PV=0$. A segunda parcela contribui $c_pG$ no bloco novo e zero no misto. Esses fatos exigem os mesmos fatores, partição, densidades e $Q$ históricos. [Localização direcional V87](https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V87/DIRECTIONAL_PROOF.md) · [Orçamento refinado V87](../NUMERIA_P93V87/moment_budget.py)

## Operador discreto e termos de baixo posto

Se $k_{t,p}$ é o núcleo Fourier real da paridade, defina $a(t)=A_0^*k_{t,p}$ e $v(t)=F^*k_{t,p}-JU_{600}^*k_{t,p}$. O uso da mesma fase e dos mesmos 12 momentos determina ambos os vetores. Para os 248 painéis montados, a regra GL144 e a partição em bandas dão os blocos

$$
C_{\rm mont}=\sum_i\omega_i(s(t_i)-\beta_{j(i)})(R^*a(t_i))v(t_i)^*,\qquad
D_{\rm mont}=\sum_i\omega_i(s(t_i)-\beta_{j(i)})v(t_i)v(t_i)^*.
$$

Aqui $s$ inclui o termo $-2$ e as doze potências primas históricas até 19. A contribuição de 23 entra pela borda. O valor de $\beta_j$ é fixo em cada banda e provém da concentração exterior e do peso de Young. Sua identidade exige os coeficientes exatos, além da regra e da ordenação. O produto por $R^*$ antes ou depois da soma produz a mesma matriz exata. A certificação da identidade de execução exige o fator diádico original e o vínculo ao hash registrado, à cabeça V97, aos átomos e à geometria. [Respostas e núcleo](../NUMERIA_P93V186/PROOF.md) · [Coeficientes históricos](../NUMERIA_P93V183/beta.py)

O polo histórico truncado pertence a $\operatorname{ran}P_{600}\subseteq\operatorname{ran}P$. Seus blocos misto e novo se anulam. Seu resto entra na perda física $\ell_p$ já usada na cabeça antiga. A borda é um termo negativo de posto um, $-a_e ee^*$, incluindo o coeficiente direcional exterior. Escreva $x=R^*A_0^*e$ e $y=V^*e$. A cabeça arquivada mantém $-a_e xx^*$ e a extensão recebe $-a_e xy^*$ e $-a_e yy^*$. Uma cota de norma para essas duas parcelas pode substituí-las. Tratar a borda inteira por Schur de posto um exige reconstruir a matriz anterior a toda a borda. Para $K\succ0$ e $a_e\ge0$, vale $K-a_e zz^*\succ0$ se e somente se $a_e z^*K^{-1}z<1$. Usar essa forma requer contabilizar a parcela antiga no mesmo termo de posto um. [Convenções de polo, borda e perdas](../NUMERIA_P93V183/NONQUADRATURE.md)

A matriz nominal estendida, antes de inserir borda faltante e painéis discretos omitidos, é

$$
\mathcal A_{\rm parcial}=
\begin{pmatrix}
R^*H_{97}R&C_{\rm mont}\\
C_{\rm mont}^*&D_{\rm mont}+(2-c_p-\ell_p)G
\end{pmatrix}.
$$

$H_{97}$ é o minorante V97 completo, com seus débitos localizados e GL24. A perda $\ell_p$ inclui os restos físicos GL144 regular e direcional, a perda excepcional, o resto de borda escalar e as perdas do polo da construção histórica. Sua extensão aparece como $-\ell_pG$, com termo cruzado zero por ortogonalidade. O resto analítico GL144 se refere à regra completa, incluindo os painéis cujos blocos discretos foram omitidos. O erro de omissão, a borda faltante e uma diferença aplicável de beta são cargas adicionais distintas, em norma das coordenadas $\operatorname{diag}(R,I)$. O raio intervalar das entradas continua no cálculo dirigido. [Fontes da cabeça e da perda V97](../NUMERIA_P93V183/v97-prepared-loss.json) · [Replay GL144](../NUMERIA_P93V185B/gl_audit.py)

## Correção exterior e teste físico

O coeficiente direcional usa o complemento da cabeça final de $3675+12$. Seja $P_*$ essa projeção e $Q_*=I-P_*$. Como o espaço final contém a localização, $Q_*\preceq Q$ e $P_*QQ_*=0$. As penalidades apoiadas em $P$ também se anulam no cruzado exterior. Se o bloco exterior tem piso $\mu>0$, seu débito de Schur é majorado por $\mu^{-1}$ vezes a norma ao quadrado da ação cruzada. Para um vetor interno, decomponha essa ação por sete bandas, polo e borda. A desigualdade de Young com pesos positivos $w_j$ de soma total um majoriza o quadrado da soma por $\sum_j\|z_j\|^2/w_j$. Nas bandas, a restrição de Fourier de $Q_*$ tem norma ao quadrado no máximo $g_j$ e o símbolo satisfaz $|s|\le21$. Isso dá $\beta_j=21^2g_j/(w_j\mu)$ multiplicando a energia interna de Fourier em cada banda. As duas outras ações têm seus débitos históricos próprios. A compressão a 662 herda esse débito do corte final. O complemento removido no corte 650 inclui modos adicionais que o orçamento exterior em $3675+12$ ainda deixa na cabeça. [Construção do orçamento exterior](https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V93B/joint.py)

Com os blocos finalmente vinculados, subtraia o deslocamento físico $h\operatorname{diag}(R^*R,G)$ e cada débito pertinente uma vez. Uma cota em norma $\rho I$ nas coordenadas precondicionadas entra diretamente no teste deslocado. A conversão para um piso físico usa a métrica acima. O Schur do bloco superior positivo pode ser calculado pela identidade residual dirigida ou limitado pelo método de momentos de $R^*R$. A prova pede o mesmo $R$ nas respostas, na cabeça e na métrica. O cotejo independente relatado na V186-E cobre 56 dos 248 painéis montados. O teste de piso finito exige o vínculo das parcelas efetivamente usadas, além das verificações restantes da montagem. O cruzamento da janela exige a cabeça final e o complemento exterior. [Schur físico V186](../NUMERIA_P93V186/PROOF.md) · [Escopo publicado V186-E](../NUMERIA_P93V186E/README.md)

## Recálculo V186-F do vínculo com a preparação V97

O SHA-256 de `prepared.json.gz` no ZIP autenticado V97 coincidiu com o membro declarado na cabeça completa `joint.json.gz`. A preparação também fixou os hashes de `refined-gram.json` e `nodes.json`. A reconstrução racional dos 384 nós, pesos e restos verificou os momentos nas três regiões históricas. A identidade algébrica de $J=F^*U_{600}$ usa os momentos lineares com os mesmos átomos e a mesma inversa de Cholesky da Gram residual. As equações de momento sobre nós distintos têm solução única no espaço de pesos racionais. Os 600 recintos de $J$ da V126 em cada setor ficaram contidos nos respectivos recintos novos. Com o recinto comum, os pisos de $G$ excederam $0{,}9669$ e $0{,}9618$. O vínculo demonstrado cobre a preparação autêntica V97 e o $J$ usado no recálculo independente, sem abrir o objeto original V116. [Recibo geométrico](geometry-replay.json) · [Verificador](geometry_replay.py)
