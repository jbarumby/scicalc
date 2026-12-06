# Demonstração de preservação exata do racional

Seja `B = 10^9`. Para qualquer inteiro não negativo `n`, a divisão euclidiana dá, unicamente, `n = B q_1 + r_0`, com `0 <= r_0 < B`. Repetindo no quociente, obtém-se uma sequência finita e única de restos `r_0, ..., r_(k-1)` tal que

`n = r_0 + r_1 B + ... + r_(k-1) B^(k-1)`.

O formatter escreve o resto de maior índice sem zeros iniciais e cada resto seguinte com exatamente nove algarismos. Como `B=10^9`, concatenar esses blocos produz exatamente a expansão decimal usual de `n`. O sinal é tratado separadamente, então a regra também vale para inteiros negativos; `n=0` é tratado diretamente.

O parser separa os mesmos blocos decimais de até nove algarismos e aplica a recorrência `x_(j+1) = B x_j + r_j`. Por indução no número de blocos, a recorrência reconstrói exatamente o mesmo `n`. Nenhuma conversão individual oferecida ao Python excede nove dígitos, portanto a cota de segurança de CPython 3.11+ nunca é acionada. Não se modifica o limite global e não se usa aproximação.

Para uma fração exata `q = a/b` já normalizada por `fractions.Fraction`, o texto contém exatamente a representação dos inteiros `a` e `b`, omitindo `/1` quando `b=1`, como faz a representação textual tradicional da classe. O parser recompõe `a` e `b` exatamente e `Fraction(a,b)` normaliza a razão. Logo o racional é preservado. Isto é uma demonstração sobre serialização; não verifica as cotas analíticas, intervalos de Arb, positividade de Gram ou a identidade de Schur.
