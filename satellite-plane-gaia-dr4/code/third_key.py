def key(n, tab):
    w = n.split(); ro = {'I': '1', 'II': '2', 'III': '3', 'IV': '4', 'V': '5', 'VI': '6'}
    if w[-1] in ro: w[-1] = ro[w[-1]]
    k = '_'.join(w).lower(); return k if k in tab else k + '_1'
