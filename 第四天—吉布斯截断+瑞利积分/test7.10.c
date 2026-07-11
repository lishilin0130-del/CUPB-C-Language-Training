#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define PI 3.1415926

struct complex
{
	float r;
	float i;
};

/*函数声明*/
float *ric(int nt,float dt,float fpeak);
void DFT(int flag,float *rt,struct complex *ct,int nt,float dt,int nw,float dw);
void IDFT(int flag,struct complex *ct,float *rt,int nt,float dt,int nw,float dw);

int main()
{
	/*定义变量*/
 	int it, nt, iw, nw,nx;
    float fpeak, *rt, dt, dw, df;
    float dx, fx, depth, vel, sx;
	struct complex *ct;
	FILE *fp;
	char vfout[100],vfpar[100];
	/*读取文件*/ 
	printf("Please input the filename of parameters:");
	scanf("%s",vfpar);
	fp=fopen(vfpar,"r");
	fscanf(fp, "vfout=%s\n", vfout);
	fscanf(fp, "nt=%d\n", &nt);
	fscanf(fp, "dt=%f\n", &dt);
	fscanf(fp, "fpeak=%f\n", &fpeak);
	fscanf(fp, "nx=%d\n", &nx);
	fscanf(fp, "dx=%f\n", &dx);
	fscanf(fp, "fx=%f\n", &fx);
	fscanf(fp, "depth=%f\n", &depth);
	fscanf(fp, "vel=%f\n", &vel);
	fscanf(fp, "sx=%f\n", &sx);
	fscanf(fp, "nw=%d\n", &nw);
	fscanf(fp, "df=%f\n", &df);
	fclose(fp);

	printf("nt=%d, dt=%f, fpeak=%f, nw=%d, df=%f\n",nt, dt, fpeak, nw, df);
	
	rt=ric(nt,dt,fpeak);
	
	fp=fopen("ric.txt","w");
	for(it=0;it<nt;it++)
	{
		fprintf(fp,"%f\t%f\n",it*dt,rt[it]);
	}
	fclose(fp);
	
	ct=(struct complex*)malloc(sizeof(struct complex)*nw);
	
	dw=2.*PI*df;
	
	DFT(-1,rt,ct,nt,dt,nw,dw);
	fp=fopen("amp.txt","w");
	for(iw=0;iw<nw;iw++)
	{
		float amp;
		amp = sqrt(ct[iw].r * ct[iw].r
             + ct[iw].i * ct[iw].i);
		fprintf(fp,"%f\t%f\n",iw*df,amp);
	}
	fclose(fp);
	/*数据处理*/
	
	IDFT(1,ct,rt,nt,dt,nw,dw); 
	
	fp=fopen("ric1.txt","w");
	for(it=0;it<nt;it++)
	{
		fprintf(fp,"%f\t%f\n",it*dt,rt[it]);
	}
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
		wl[it]=(1-2*tmp2)*exp(-tmp2);
	}
	return wl;
 } 


void DFT(int flag,float *rt,struct complex *ct,int nt,float dt,int nw,float dw)
{
	int it,iw;
	float w,t,wt;
	for(iw=0;iw<nw;iw++)
	{
		ct[iw].r=ct[iw].i=0.;
		w=iw*dw;
		for(it=0;it<nt;it++)
		{
			t=it*dt;
			wt=t*w*flag;
			ct[iw].r+=rt[it]*cos(wt);
			ct[iw].i+=rt[it]*sin(wt);
		 }
		ct[iw].r*=dt;
		ct[iw].i*=dt;
	}
}


void IDFT(int flag, struct complex *ct, float *rt,int nt, float dt, int nw, float dw)
{
	int it, iw;
	float t, w, wt;
	for(it=0;it<nt;it++)
	{
		rt[it]=0.;
		t=it*dt;
		for(iw=0;iw<nw;iw++)
		{
			w=iw*dw;
			wt=w*t*flag;
			rt[it]+=ct[iw].r*cos(wt)-ct[iw].i*sin(wt);
		}
		rt[it]*=2.*dw*0.5/PI;
	}
	
}
