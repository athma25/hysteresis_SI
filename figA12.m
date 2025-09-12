clear all
close all hidden

dat=readtable('fert_data','VariableNamingRule','preserve');

pots=unique(dat.Pot);	% Pot names

np=length(pots);	% Number of pots

fig1=figure('Position',[450 70 600 920]);

%% Germination
% Data wrangling
germ_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.Germ(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	germ_dat(i,1,1:tl)=temp;
	temp=dat.Germ(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	germ_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.Germ(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	germ_dat(i,1,1:tl)=temp;
	temp=dat.Germ(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	germ_dat(i,2,1:tl)=temp;
end

germ_sum=NaN(9,2,3);
for i=1:9
	germ_sum(i,1,1)=mean(germ_dat(i,1,:),"omitnan");
	temp=squeeze(germ_dat(i,1,~isnan(squeeze(germ_dat(i,1,:)))));
	germ_sum(i,1,2:3)=bootci(999,@mean,temp); 
	germ_sum(i,2,1)=mean(germ_dat(i,2,:),"omitnan");
	temp=squeeze(germ_dat(i,2,~isnan(squeeze(germ_dat(i,2,:)))));
	germ_sum(i,2,2)=std(germ_dat(i,2,:),"omitnan");
	germ_sum(i,2,2:3)=bootci(999,@mean,temp);
end

subplot(4,2,1)
ax11=gca;
ax11.FontSize=10;
cmap=lines(4);
xlim([0 100]);
xticks(0:25:100);
ylim([0 40]);
arrow([xf(1:end-1)' squeeze(germ_sum(1:end-1,1,1))],[xf(2:end)' squeeze(germ_sum(2:end,1,1))]);
hold 'on'
patch([xf(1:5) fliplr(xf(1:5))],[squeeze(germ_sum(1:5,1,2))' fliplr(squeeze(germ_sum(1:5,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xf(5:9) fliplr(xf(5:9))],[squeeze(germ_sum(5:9,1,2))' fliplr(squeeze(germ_sum(5:9,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'
myTxtFmt(ylabel('# Germinations'),15,0);
myTxtFmt(title('Starting forward','FontWeight','normal'),16,0);

subplot(4,2,2)
ax12=gca;
ax12.FontSize=10;
xlim([0 100]);
xticks(0:25:100);
ylim([0 40]);
arrow([xb(1:end-1)' squeeze(germ_sum(1:end-1,2,1))],[xb(2:end)' squeeze(germ_sum(2:end,2,1))]);
hold 'on'
patch([xb(1:5) fliplr(xb(1:5))],[squeeze(germ_sum(1:5,2,2))' fliplr(squeeze(germ_sum(1:5,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:9) fliplr(xb(5:9))],[squeeze(germ_sum(5:9,2,2))' fliplr(squeeze(germ_sum(5:9,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'
myTxtFmt(title('Starting backward','FontWeight','normal'),16,0);

%% Disease
% Data wrangling
dis_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.Disease(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	dis_dat(i,1,1:tl)=temp;
	temp=dat.Disease(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	dis_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.Disease(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	dis_dat(i,1,1:tl)=temp;
	temp=dat.Disease(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	dis_dat(i,2,1:tl)=temp;
end

dis_sum=NaN(9,2,3);
for i=1:9
	dis_sum(i,1,1)=mean(dis_dat(i,1,:),"omitnan");
	temp=squeeze(dis_dat(i,1,~isnan(squeeze(dis_dat(i,1,:)))));
	dis_sum(i,1,2:3)=bootci(999,@mean,temp); 
	dis_sum(i,2,1)=mean(dis_dat(i,2,:),"omitnan");
	temp=squeeze(dis_dat(i,2,~isnan(squeeze(dis_dat(i,2,:)))));
	dis_sum(i,2,2)=std(dis_dat(i,2,:),"omitnan");
	dis_sum(i,2,2:3)=bootci(999,@mean,temp);
end

subplot(4,2,3)
ax21=gca;
ax21.FontSize=10;
cmap=lines(4);
xlim([0 100]);
xticks(0:25:100);
ylim([0 8]);
arrow([xf(1:end-1)' squeeze(dis_sum(1:end-1,1,1))],[xf(2:end)' squeeze(dis_sum(2:end,1,1))]);
hold 'on'
patch([xf(1:5) fliplr(xf(1:5))],[squeeze(dis_sum(1:5,1,2))' fliplr(squeeze(dis_sum(1:5,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xf(5:9) fliplr(xf(5:9))],[squeeze(dis_sum(5:9,1,2))' fliplr(squeeze(dis_sum(5:9,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'
myTxtFmt(ylabel('# Diseased seeds'),15,0);

subplot(4,2,4)
ax22=gca;
ax22.FontSize=10;
xlim([0 100]);
xticks(0:25:100);
ylim([0 8]);
arrow([xb(1:end-1)' squeeze(dis_sum(1:end-1,2,1))],[xb(2:end)' squeeze(dis_sum(2:end,2,1))]);
hold 'on'
patch([xb(1:5) fliplr(xb(1:5))],[squeeze(dis_sum(1:5,2,2))' fliplr(squeeze(dis_sum(1:5,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:9) fliplr(xb(5:9))],[squeeze(dis_sum(5:9,2,2))' fliplr(squeeze(dis_sum(5:9,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'

%% H2O
% Data wrangling
h2o_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.H2O(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	h2o_dat(i,1,1:tl)=temp;
	temp=dat.H2O(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	h2o_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.H2O(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	h2o_dat(i,1,1:tl)=temp;
	temp=dat.H2O(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	h2o_dat(i,2,1:tl)=temp;
end

h2o_sum=NaN(9,2,3);
for i=1:9
	h2o_sum(i,1,1)=mean(h2o_dat(i,1,:),"omitnan");
	temp=squeeze(h2o_dat(i,1,~isnan(squeeze(h2o_dat(i,1,:)))));
	h2o_sum(i,1,2:3)=bootci(999,@mean,temp); 
	h2o_sum(i,2,1)=mean(h2o_dat(i,2,:),"omitnan");
	temp=squeeze(h2o_dat(i,2,~isnan(squeeze(h2o_dat(i,2,:)))));
	h2o_sum(i,2,2)=std(h2o_dat(i,2,:),"omitnan");
	h2o_sum(i,2,2:3)=bootci(999,@mean,temp);
end

subplot(4,2,5)
ax31=gca;
ax31.FontSize=10;
cmap=lines(4);
xlim([0 100]);
xticks(0:25:100);
ylim([0 370]);
arrow([xf(1:end-1)' squeeze(h2o_sum(1:end-1,1,1))],[xf(2:end)' squeeze(h2o_sum(2:end,1,1))]);
hold 'on'
patch([xf(1:5) fliplr(xf(1:5))],[squeeze(h2o_sum(1:5,1,2))' fliplr(squeeze(h2o_sum(1:5,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xf(5:9) fliplr(xf(5:9))],[squeeze(h2o_sum(5:9,1,2))' fliplr(squeeze(h2o_sum(5:9,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'
myTxtFmt(ylabel('Water flux (ml)'),15,0);

subplot(4,2,6)
ax32=gca;
ax32.FontSize=10;
xlim([0 100]);
xticks(0:25:100);
ylim([0 370]);
arrow([xb(1:end-1)' squeeze(h2o_sum(1:end-1,2,1))],[xb(2:end)' squeeze(h2o_sum(2:end,2,1))]);
hold 'on'
patch([xb(1:5) fliplr(xb(1:5))],[squeeze(h2o_sum(1:5,2,2))' fliplr(squeeze(h2o_sum(1:5,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:9) fliplr(xb(5:9))],[squeeze(h2o_sum(5:9,2,2))' fliplr(squeeze(h2o_sum(5:9,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'

%% Yield
% Data wrangling
w_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.Weight(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	w_dat(i,1,1:tl)=temp;
	temp=dat.Weight(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	w_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.Weight(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	w_dat(i,1,1:tl)=temp;
	temp=dat.Weight(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	w_dat(i,2,1:tl)=temp;
end

w_sum=NaN(9,2,3);
for i=1:9
	w_sum(i,1,1)=mean(w_dat(i,1,:),"omitnan");
	temp=squeeze(w_dat(i,1,~isnan(squeeze(w_dat(i,1,:)))));
	w_sum(i,1,2:3)=bootci(999,@mean,temp); 
	w_sum(i,2,1)=mean(w_dat(i,2,:),"omitnan");
	temp=squeeze(w_dat(i,2,~isnan(squeeze(w_dat(i,2,:)))));
	w_sum(i,2,2)=std(w_dat(i,2,:),"omitnan");
	w_sum(i,2,2:3)=bootci(999,@mean,temp);
end

subplot(4,2,7)
ax41=gca;
ax41.FontSize=10;
cmap=lines(4);
xlim([0 100]);
xticks(0:25:100);
ylim([1 4.5]);
arrow([xf(1:end-1)' squeeze(w_sum(1:end-1,1,1))],[xf(2:end)' squeeze(w_sum(2:end,1,1))]);
hold 'on'
patch([xf(1:5) fliplr(xf(1:5))],[squeeze(w_sum(1:5,1,2))' fliplr(squeeze(w_sum(1:5,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xf(5:9) fliplr(xf(5:9))],[squeeze(w_sum(5:9,1,2))' fliplr(squeeze(w_sum(5:9,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'
myTxtFmt(ylabel('Dry weight (g)'),15,0);
myTxtFmt(xlabel('% inorganic fertilizer'),15,0);

subplot(4,2,8)
ax42=gca;
ax42.FontSize=10;
xlim([0 100]);
xticks(0:25:100);
ylim([1 4.5]);
arrow([xb(1:end-1)' squeeze(w_sum(1:end-1,2,1))],[xb(2:end)' squeeze(w_sum(2:end,2,1))]);
hold 'on'
patch([xb(1:5) fliplr(xb(1:5))],[squeeze(w_sum(1:5,2,2))' fliplr(squeeze(w_sum(1:5,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:9) fliplr(xb(5:9))],[squeeze(w_sum(5:9,2,2))' fliplr(squeeze(w_sum(5:9,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'
myTxtFmt(xlabel('% inorganic fertilizer'),15,0);

printPdf(fig1,'figA12');
