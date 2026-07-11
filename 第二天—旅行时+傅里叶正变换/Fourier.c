#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define PI 3.1415926

float *ric(int nt,float dt,float fpeak);
void caltime(float *t,int nx,float dx,float fx,float depth,float vel,float sx);

struct complex
{
	float r;
	float i;
};

void DFT(int flag,float *rt,struct complex *ct,int nt,float dt,int nw,float dw);

int main()
{
	//1.变量声明
	int nt,nx,it,ix,nt0,nw,iw;
	float dt,fpeak,dx,fx,sx,depth,vel,*rt,**data,*t,df,dw,amp;
	char vfpar[100],vfout[100];
	FILE *fp;
	struct complex *ct;
	
	//2.读取参数
	printf("Please input the filename of parameters:");
	scanf("%s",vfpar);
	fp=fopen(vfpar,"r");
	fscanf(fp,"vfout=%s\n",vfout);
	fscanf(fp,"nt=%d\n",&nt);
	fscanf(fp,"dt=%f\n",&dt);
	fscanf(fp,"fpeak=%f\n",&fpeak);
	fscanf(fp,"nx=%d\n",&nx);
	fscanf(fp,"dx=%f\n",&dx);
	fscanf(fp,"fx=%f\n",&fx);
	fscanf(fp,"depth=%f\n",&depth);
	fscanf(fp,"vel=%f\n",&vel);
	fscanf(fp,"sx=%f\n",&sx);
	fscanf(fp,"nw=%d\n",&nw);
	fscanf(fp,"df=%f\n",&df);
	fclose(fp);
	
	printf("nt=%d,dt=%f,fpeak=%f\n",nt,dt,fpeak);
	//3.生成子波
	rt=ric(nt,dt,fpeak);
	
	//4.分配内存
	ct=(struct complex*)malloc(sizeof(struct complex)*nw);
	for(iw=0;iw<nw;iw++) ct[iw].r=ct[iw].i=0.;
	
	//5.Fourier变换
	dw=2.*PI*df;
	DFT(-1,rt,ct,nt,dt,nw,dw);
	 
	//6.输出文件
	fp=fopen("amp.txt","w");
	for(iw=0;iw<nw;iw++)
	{
		amp=sqrt(pow(ct[iw].r,2)+pow(ct[iw].i,2));
		fprintf(fp,"%f\t%f\n",iw*df,amp);
	}
	fclose(fp);
	return 0;
}

void DFT(int flag,float *rt,struct complex *ct,int nt,float dt,int nw,float dw)
{
	int iw,it;
	float w,t,wt;
	
	for(iw=0;iw<nw;iw++)
	{
		w=iw*dw*flag;
		for(it=0;it<nt;it++)
		{
			t=it*dt;
			wt=w*t;
			ct[iw].r+=rt[it]*cos(wt);
			ct[iw].i+=rt[it]*sin(wt);
		}
		ct[iw].r*=dt;
		ct[iw].i*=dt;
	}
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
 
void caltime(float *t,int nx,float dx,float fx,float depth,float vel,float sx)
{
	int ix;
	float gx,x;
	for(ix=0;ix<nx;ix++)
	{
		gx=fx+ix*dx;
		x=gx-sx;
		t[ix]=(sqrt(x*x+4*depth*depth))/vel;
	}
}

