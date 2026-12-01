#!/bin/bash
O=/scr1/users/gandalm/wen_fillin/gate/sqtl_female
ls -la $O
zcat $O/chr22.nominal.txt.gz | awk '{d=$3; if(d<0)d=-d; if(d>m)m=d; n++} END{print "filtered rows",n,"max|dist|",m}'
zcat $O/chr22.win2e6.nominal.txt.gz | awk '{d=$3; if(d<0)d=-d; if(d>m)m=d; n++; if(d<=1000000)k++} END{print "win2e6 rows",n,"max|dist|",m,"keep",k}'
zcat $O/chr22.win2e6.nominal.txt.gz | head -3
