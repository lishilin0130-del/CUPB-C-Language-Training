#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415926

float *ric(int nt,float dt,float fpeak);

int main(){
	FILE *fp;
	float *rt,dt,fpeak;
	int nt,it; 
	char vfpar[100],vfout[100];
	printf("Please input the filename of parameters:");
	scanf("%s",vfpar);
	fp=fopen(vfpar,"r");
	fscanf(fp,"vfout=%s\n",vfout);
	fscanf(fp,"nt=%d\n",&nt);
	fscanf(fp,"dt=%f\n",&dt);
	fscanf(fp,"fpeak=%f\n",&fpeak);
	
//	printf("Please input nt,dt,fpeak:");
//	scanf("%d,%f,%f",&nt,&dt,&fpeak);
	printf("nt:%d,dt:%f,fpeak:%f\n",nt,dt,fpeak);
	
	rt=ric(nt,dt,fpeak);
	
	fp=fopen("ric.txt","w");
	for(it=0;it<nt;it++)
	fprintf(fp,"%f\t%f\n",it*dt,rt[it]);
	fclose(fp);
	
	fp=fopen(vfout,"wb");
	fwrite(rt,sizeof(float),nt,fp);
	fwrite(rt,sizeof(float),nt,fp);
	fclose(fp);
	
	return 0;
}                                                                                                                                                                                       
float *ric(int nt,float dt,float fpeak)
{
	int it;
	float t,tmp1,tmp2,*wl;
	wl=(float *)malloc(sizeof(float)*nt);
	
	for(it=0;it<nt;it++)
	{
		t=it*dt-1./fpeak;
		tmp1=PI*fpeak*t;
		tmp2=tmp1*tmp1;
		wl[it]=(1-2.*tmp2)*exp(-tmp2);
		}	
	return wl;
}

