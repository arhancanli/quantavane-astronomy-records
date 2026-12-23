# name -> CAS (digits). Same families as the lists of Binet 2026 app. I and Holmberg 2026 table 4 (HITRAN cross-section species).
S=dict([l.rsplit('|',1) for l in '''Dimethyl sulfide|75183
Dimethyl disulfide|624920
Ethyl mercaptan|75081
Methanethiol|74931
Ethylene sulfide|420122
Propylene sulfide|1072431
1-Propanethiol|107039
2-Propanethiol|75332
2-Methyl-1-propanethiol|513440
tert-Butylmercaptan|75661
Diethyl sulfide|352932
Thiophene|110021
Tetrahydrothiophene|110010
Cyclohexanethiol|1569693
Benzenethiol|108985
Dimethyl sulfoxide|67685
Thioglycol|60242
Dimethyl sulfate|77781
Diethyl sulfate|64675
Methyl isothiocyanate|556616
Allyl isothiocyanate|57067
Methanesulfonyl chloride|124630
Perchloromethyl mercaptan|594423
Allene|463490
Propyne|74997
Cyclopropane|75194
Propene|115071
Propane|74986
Butane|106978
Isobutane|75285
1-Butyne|107006
1,3-Butadiene|106990
1-Butene|106989
2-Butene|107017
Isobutene|115117
1-Pentene|109671
2-Methyl-1-butene|563462
2-Methyl-2-butene|513359
cis-2-Pentene|627203
trans-2-Pentene|646048
3-Methyl-1-butene|563451
Cyclopentane|287923
Isopentane|78784
Pentane|109660
Cyclopentene|142290
Isoprene|78795
Cyclohexene|110838
1-Hexene|592416
2-Methyl-1-pentene|763291
2-Methyl-2-pentene|625274
4-Methyl-1-pentene|691372
cis-4-Methyl-2-pentene|691383
Cyclohexane|110827
2,2-Dimethylbutane|75832
2,3-Dimethylbutane|79298
3-Methylpentane|96140
Hexane|110543
Isohexane|107835
Benzene|71432
Cycloheptene|628922
1-Heptene|592767
Cycloheptane|291645
2,4-Dimethylpentane|108087
3-Methylhexane|589344
Heptane|142825
Toluene|108883
Ethylbenzene|100414
m-Xylene|108383
o-Xylene|95476
p-Xylene|106423
4-Vinyl-1-cyclohexene|100403
1-Octene|111660
2,4,4-Trimethyl-1-pentene|107391
2,4,4-Trimethyl-2-pentene|107404
Cyclooctane|292648
Isooctane|540841
Octane|111659
Styrene|100425
Vinyl toluene|622979
1,2,3-Trimethylbenzene|526738
2-Ethyltoluene|611143
3-Ethyltoluene|620144
4-Ethyltoluene|622968
Cumene|98828
Isocumene|103651
Mesitylene|108678
1-Nonene|124118
n-Nonane|111842
Tetralin|119642
1,2,3,4-Tetramethylbenzene|488233
1,2,3,5-Tetramethylbenzene|527537
3-Carene|13466789
sec-Butylbenzene|135988
tert-Butylbenzene|98066
alpha-Pinene|80568
beta-Pinene|127913
D-Limonene|5989275
DL-Limonene|138863
Myrcene|123353
1-Decene|872059
Cyclodecane|293969
n-Decane|124185
Naphthalene|91203
1-Undecene|821954
n-Undecane|1120214
n-Tridecane|629505
n-Tetradecane|629594
Pentadecane|629629
Hexadecane|544763
Chloroethane|75003
Allyl chloride|107051
Bromoethane|74964
Dichloromethane|75092
Chloromethane|74873
Bromomethane|74839
Iodomethane|74884
Vinyl chloride|75014
Chloroform|67663
1,2-Dichloroethane|107062
Acetonitrile|75058
Ethyl cyanide|107120
Acrylonitrile|107131
Methacrylonitrile|126987
Benzonitrile|100470
Methylamine|74895
Dimethylamine|124403
Trimethylamine|75503
Ethylamine|75047
Allylamine|107119
Aniline|62533
Pyridine|110861
4-Picoline|108894
2-Vinylpyridine|100696
o-Toluidine|95534
2,6-Diethylaniline|579668
N,N-Diethylaniline|91667
Quinoline|91225
tert-Amylamine|594398
Amyl nitrate|1002160
Nitromethane|75525
1,1-Dimethylhydrazine|57147
N,N-Dimethylformamide|68122
Methanol|67561
Ethanol|64175
Dimethyl ether|115106
Acetone|67641
Acetaldehyde|75070
Methyl formate|107313
Acetic acid|64197
Formic acid|64186
Dimethyl carbonate|616386
Isobutenal|78853
Tetramethylsilane|75763
Ethane|74840
Ethylene|74851'''.split('\n')])
