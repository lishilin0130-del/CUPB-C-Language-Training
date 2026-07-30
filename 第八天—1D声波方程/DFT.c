#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415926

int main()
{
	char vfin[100],vfout[100];
	int nt,nw,it,iw;
	float dt,df,dw,*rt,t,w,r,i,amp;
	FILE *fpin,*fpout;
	
	printf("Please input vfin:");
	scanf("%s",vfin);
	printf("Please input vfout:");
	scanf("%s",vfout);	
	printf("Please input nt,dt,nw,df:");
	scanf("%d,%f,%d,%f",&nt,&dt,&nw,&df);
	
	rt=(float *)malloc(sizeof(float)*nt);
	fpin=fopen(vfin,"r");
	it=0;
	while(!feof(fpin)&&it<nt)
	{
		if(it<nt)
		fscanf(fpin,"%f\t%f\n",&t,&rt[it]);
		it++;
	}
	fclose(fpin);
	
	fpout=fopen(vfout,"w");
	dw=2.*PI*df;
	for(iw=0;iw<nw;iw++)
	{
		if(iw%100==0) printf("iw:%d,nw:%d\n",iw,nw);
		w=iw*dw;
		r=i=0.;
		for(it=0;it<nt;it++)
		{
			t=it*dt;
			r+=rt[it]*cos(w*t);
			i+=rt[it]*sin(w*t);
		}
		r*=dt;
		i*=dt;
		amp=sqrt(r*r+i*i);
		fprintf(fpout,"%.6f\t%.9e\n",(double)iw*df,(double)amp);
	}
	fclose(fpout);
	return 0;
}
