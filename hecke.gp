M=Map()
MF=Map()
MEB=Map()

forstep(k=4,32,2,print(k);mapput(~M,k,mfinit([15,k],0)); mapput(~MEB,k,mfeigenbasis(mapget(M,k))))

f(k)=
{
  print(k);
  mapput(MF,k,List());
  foreach(mapget(MEB,k), form,
       current=mapget(MF, k);
       if( (mfcoef(form,3)==3^(k/2)/3) && (mfcoef(form,5)==5^(k/2)/5),
        f2=mfcoef(form, 2);
        f7=mfcoef(form, 7);
     
        val=[form,f2,f7];
        mapput(~MF,k,val); \\listput(~MF,k,listput(current,val))
        print(val););
  );
}

forstep(k=4,32,4,f(k));

 foreach(MF, k, write(concat("hecke/GP_H7_",Str(k[1][1])), k[1][2][3]))
 foreach(MF, k, write(concat("hecke/GP_H2_",Str(k[1][1])), k[1][2][2]))

\\f= (k)->print(k);mapput(MF,k,List());foreach(mapget(MEB,k),form,current=mapget(MF,k);if((mfcoef(form,3)==3^(k/2)/3)&&(mfcoef(form,5)==5^(k/2)/5),f2=mfcoef(form,2);f37=mfcoef(form,37);val=[form,f2,f37];mapput(~MF,k,listput(current,val));print(val););)