# Redução conjunta do débito e do complemento de Schur para 19

Use a mesma largura racional, o mesmo corte $N=3450$ e os mesmos pesos $w_i$ da V81. A localização V85 diminui os fatores de Young aplicados à Gram $B$ da cabeça e reduz o débito escalar no complemento dos 600 modos. Os termos físicos de polo e borda conservam a normalização e a cota da V81. [Localização](LOCALIZATION.md) · [Referência V81](../NUMERIA_P93V81/PROOF.md)

## Cotas sobre as bandas

Para cada $k$ inteiro com $0\le k<32T$, Arb avalia o símbolo completo $s_{11}$ no intervalo exato $[k/32,(k+1)/32]$. A parte arquimediana usa a digama complexa com parte real do argumento igual a $1/4$. A soma inclui os onze cossenos com os respectivos sinais. As 144.000 células cobrem $[0,T]$ e dão as cotas racionais $S_i$ de $|s_{11}|$ nas bandas em ordem crescente

$$
(S_i)=(39/2,23/2,47/4,25/2,49/4,47/4,12).
$$

A banda dominante $[4250,4500]$ passa de $S=20$ para $S=12$. Em cada paridade, $g_i$ é o menor entre as cotas certificadas da V81 e da nova cauda de Bessel. Escreva $F_i$ para a transformada restrita à banda, com a medida $dt/\pi$ no setor, e $G_i=(F_iP)^*F_iP$. Para $C_i=(F_iP)^*s_{11}(F_iQ)$, obtém-se

$$
C_iC_i^*\preceq S_i^2 g_i G_i,\qquad
\| (F_iQ)^*s_{11}(F_iQ)\|\le S_i g_i.
$$

A primeira desigualdade segue aplicando a cota $\|F_iQ\|^2\le g_i$ ao adjunto de $C_i$. A segunda segue da mesma cota e do limite de $|s_{11}|$ na banda. Junto aos termos de polo, borda e erro escalar já limitados na V81, a soma $\sum_i S_i g_i$ dá o novo piso $\mu$.

## Ordem de Loewner da cabeça suficiente

A decomposição do acoplamento $C$ tem sete bandas, um polo e um termo de borda. Cauchy–Schwarz com os pesos positivos fixos dá $CC^*/\mu\preceq R_{85}$. Em cada banda, o coeficiente dirigido de $G_i$ é uma cota superior de $S_i^2g_i/(w_i\mu)$. No polo, o débito positivo é escalar. Na borda, multiplica o produto externo já presente na V81. O código verifica que cada coeficiente novo é menor ou igual ao correspondente da V81 e que $\mu$ cresce. As Grams positivas e o coeficiente escalar permitem concluir $R_{85}\preceq R_{81}$ diretamente.

Na cabeça física, as duas reduções de Young diminuem $B$ em ordem de Loewner e a redução de $c$ diminui o débito escalar acima da localização. Portanto $H_{85}=A_{85}-R_{85}\succeq A_{81}-R_{81}$. A comparação se aplica a cada compressão no mesmo modelo. O novo piso da cauda e a redução de $R$ diminuem a cota superior calculada para $\|D^{-1}C^*\|$, dada por $\sqrt{\|R_{85}\|/\mu}$. As Grams de bandas disjuntas satisfazem $\sum_i G_i\preceq I$, permitindo usar o máximo dos coeficientes em cada setor.

| Cota superior dirigida | Par | Ímpar |
| --- | ---: | ---: |
| Coeficiente de Gram em $[4250,4500]$ | $3{,}330\times10^{-47}$ | $1{,}865\times10^{-47}$ |
| Norma de eliminação | $1{,}210\times10^{-23}$ | $9{,}055\times10^{-24}$ |

O coeficiente anterior da banda em ambas as paridades era inferior a $1{,}575\times10^{-40}$. Em relação ao valor racional usado na V81, as novas cotas são mais de 4,73 milhões de vezes menores no setor par e mais de 8,44 milhões no ímpar. O piso novo da cauda é maior que $0{,}227426999999$ nos dois setores.

O orçamento certifica essas desigualdades e preserva qualquer piso de cabeça que a V84 demonstre no mesmo corte. A recertificação do cruzamento ainda exige a cabeça completa. Este cálculo usou recintos escalares e a série de Bessel, sem montagem de novas matrizes. [Orçamento exato](schur.json) · [Prova da concentração](BESSEL.md)
