#include<stdio.h>
#include<stdlib.h>
#include<math.h>

struct coordinate{
  double x,y,z;
};

typedef struct coordinate vett;

vett der(vett, double, double, double);
vett sum(vett,vett);
vett prod(vett,double);
vett rk4(vett, double,double,double,double);
void periodo(double traiettoria[], double,double);

int main(int argc, char* argv[]){
  
  double a,b,p,dt,tmax,tempo;
  vett vect;
  int i,numgiri;
  FILE* f;
  double *C, C0, errC,period;
  double *traiettoria;

  if(argc!=9){
    fprintf(stderr, "Riavvia %s. \nInserisci i parametri nell'ordine:\n1 -a\n2 - b\n3 - rho\n4 - X\n5 - Y\n6 - Z\n7 - dt\n8 - tempo totale\n\n", argv[0]);
    exit(EXIT_FAILURE);
  }

  a=atof(argv[1]);
  b=atof(argv[2]);
  p=atof(argv[3]);
  vect.x=atof(argv[4]);
  vect.y=atof(argv[5]);
  vect.z=atof(argv[6]);
  dt=atof(argv[7]);
  tmax=atof(argv[8]);
  
  numgiri=(int)(tmax/dt)+0.5;
  tempo=dt;
  
  f=fopen("output.dat","w");

  traiettoria=(double*)calloc(numgiri,sizeof(double));
    if(traiettoria==NULL){
      printf("\nNon c'è spazio in memoria.\n");
      exit(1);
    }

    C0=log(vect.x)-vect.x+log(vect.y)-vect.y+vect.z;
    fprintf(f,"#Valore iniziale di C = %.15lf", C0);
    
    C=(double*)calloc(numgiri,sizeof(double));
    if(C==NULL){
      printf("\nNon c'è spazio in memoria.\n");
      exit(1);
    }

    fprintf(f,"\n#Nelle colonne: TEMPO - X - Y - Z - C - ERRORE SU C");
    
    for(i=0;i<numgiri;i++){
      vect=rk4(vect,a,b,p,dt);
      traiettoria[i]=vect.x;
      C[i]=log(vect.x)-vect.x+log(vect.y)-vect.y+vect.z;
      errC=(C[i]-C0)/C0;
      fprintf(f,"\n%lf  %.10lf  %.10lf  %.10lf  %.15lf  %.15lf",tempo,vect.x,vect.y,vect.z,C[i],errC);
      tempo+=dt;
    }
    printf("\n\nAl tempo %.2lf X=%.7lf, Y=%.7lf, Z=%.7lf\n\n", tmax,vect.x,vect.y,vect.z);
    fclose(f);
    
    periodo(traiettoria,dt,numgiri);

    free(traiettoria);
    free(C);
    
    return (0);
}

vett der(vett st, double a, double b, double p){
  vett pos;
  pos.x=st.x*(a*(1.-st.x)+0.5*(1.-st.y)+b*(1.-st.z));
  pos.y=st.y*((-0.5)*(1.-st.x)+b*(st.y-st.z));
  pos.z=st.z*(p*(1.-st.x)+0.1*(2.-st.y-st.z));
  return pos;
}

vett sum(vett sta, vett stb){
  vett pos;
  pos.x=sta.x+stb.x;
  pos.y=sta.y+stb.y;
  pos.z=sta.z+stb.z;
  return pos;
}

vett prod(vett st, double c){
  vett pos;
  pos.x=st.x*c;
  pos.y=st.y*c;
  pos.z=st.z*c;
  return pos;
}

vett rk4(vett st, double a, double b,double p,double dt){
  vett pos,k1,k2,k3,k4;
  k1=der(st,a,b,p);
  k2=der(sum(st,prod(k1,0.5*dt)),a,b,p);
  k3=der(sum(st,prod(k2,0.5*dt)),a,b,p);
  k4=der(sum(st,prod(k3,dt)),a,b,p);
  pos=sum(st,prod(sum(sum(sum(k1,prod(k2,2.)),prod(k3,2.)),k4),dt/6.));
  return pos;
}

void periodo(double traiettoria[],double dt, double numgiri){
  int i,j,k,r=0,s=0,tempo,t2;
  int numintercette=0,numdifferenze;
  double *intercette, *differenze;
  FILE*p;
  double max, min, point, per;


  //PRENDO UN VALORE DI RIFERIMENTO 
  point=traiettoria[0];

  //CALCOLO QUANTE SONO IN TUTTO LE INTERCETTE
  for(i=0;i<numgiri;i++){
    if((traiettoria[i]<=point && traiettoria[i-1]>point) || (traiettoria[i]>=point && traiettoria[i-1]<point)){
	numintercette++;
      }
      if(traiettoria[i]==point){
	i++;
      }
  }

  //PRENOTO LA MEMORIA PER IL VETTORE CHE LE CONTERRA'
  intercette=(double*)calloc(numintercette,sizeof(double));
  if(intercette==NULL){
    fprintf(stderr,"\nNon c'è spazio in memoria\n");
    exit(1);
  }

  //METTO I VALORI DELLE INTERCETTE NEI VETTORI
  tempo=0;
  t2=0;
  for(i=0;i<numgiri;i++){
      if((traiettoria[i]<=point && traiettoria[i-1]>point) || (traiettoria[i]>=point && traiettoria[i-1]<point)){
	intercette[r]=t2+(dt*(point-traiettoria[i-1])/(traiettoria[i]-traiettoria[i-1]));
	r++;
      }
      if(traiettoria[i]==point){
	i++;
      }
    t2=tempo;
    tempo=dt*(i+1);
  }

  //CALCOLO LE DIFFERENZE TRA LE INTERCETTE E LE METTO IN UN VETTORE
  numdifferenze=numintercette-1;
  differenze=(double*)calloc(numdifferenze,sizeof(double));
  if(differenze==NULL){
    fprintf(stderr,"\nNon c'è spazio in memoria.\n");
    exit(1);
  }

  for(k=0;k<numintercette;k++){
    if(k>0){
      differenze[s]=intercette[k]-intercette[k-1];
      s++;
    }
  }
  //STAMPA SUL FILE periodo.dat
  p=fopen("periodo.dat","w");
  fprintf(p,"\n\npoint= %lf", point);
  fprintf(p,"\n\nIntercette: \n");
  for(i=0;i<numintercette;i++){
    fprintf(p,"\n%d:  %lf", i+1,intercette[i]);
  }
  
  fprintf(p,"\n\nDistanze tra le intercette: \n");
  for(j=0;j<numdifferenze;j++){
    fprintf(p,"\nTra la %d e la %d:  %lf", j+1,j+2,differenze[j]);
  }

  per=0;

  if(numdifferenze%2==0){
    for(i=0;i<numdifferenze;i++){
      per+=differenze[i];
    }
    per=2.*(per/numdifferenze);
  }else if(numdifferenze%2==1){
    for(i=0;i<(numdifferenze-1);i++){
      per+=differenze[i];
    }
    per=2.*(per/(numdifferenze-1));
  }
  
  fprintf(p,"\n\nPeriodo: %lf\n\n", per);
  
  fclose(p);
  free(intercette);
  free(differenze);


}
