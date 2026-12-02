// PlasValidate report — RENDER SCRIPT (readable source)
// Source of truth for the report's client-side render(). Do NOT hand-edit
// report_template.html; run `python -m plasvalidate.report.build_template`
// to regenerate it. The /*__BOOT__*/ sentinel (kept verbatim by the build)
// is where generate_report.py injects the render({...}) / live-poll bootstrap.
(function(){
  var C={cds:'#0B6E64',prom:'#A16B1B',ori:'#7A4FB0',rna:'#C0392B',bind:'#2A7DAE',misc:'#6C7976'};
  var FONT='system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif';
  function tkey(t){t=(t||'').toLowerCase();
    if(t.indexOf('cds')>=0)return'cds'; if(t.indexOf('promoter')>=0)return'prom';
    if(t.indexOf('origin')>=0||t.indexOf('rep_')>=0)return'ori'; if(t.indexOf('rna')>=0)return'rna';
    if(t.indexOf('bind')>=0)return'bind'; return'misc';}
  // HTML-escape, quotes included, so it is safe in text and in quoted attributes (title="..", href="..")
  function esc(s){return String(s==null?'':s).replace(/[&<>"']/g,function(c){return{'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c];});}
  function n(v){return v==null?'-':Number(v).toLocaleString();}
  function p2(v){var f=parseFloat(v);return isNaN(f)?null:f.toFixed(2);}   // percent -> ##.##
  function dur(s){s=Math.round(s);if(s<60)return s+'s';var m=Math.floor(s/60),r=s%60;return m+'m '+(r<10?'0':'')+r+'s';}
  function durf(s){if(s==null)return '-';if(s<1)return Math.round(s*1000)+'ms';if(s<60)return (Math.round(s*10)/10)+'s';return dur(s);}
  function wfColor(name){var n=String(name).split(':')[0].split('.')[0];
    return {concat:'#7A4FB0',trim:'#2A7DAE',predict:'#B7791F',subsample:'#2A7DAE',assemble:'#0B6E64',
      flye:'#0B6E64',miniasm:'#0B6E64',canu:'#0B6E64',deconcat:'#5AA79F',reconcile:'#0A544C',polish:'#7A4FB0',reorient:'#B7791F',
      annotate:'#2A7DAE',variants:'#C0392B'}[n]||'#7C8A87';}
  function buildWaterfall(tl){
    if(!tl||!tl.spans||!tl.spans.length)return '';
    var total=tl.total||1,rows='';
    tl.spans.forEach(function(s){
      var left=Math.max(0,s.off/total*100),w=Math.max(s.dur/total*100,0.5);
      rows+='<div class="wf-row"><span class="wf-name" style="padding-left:'+((s.depth||0)*14)+'px" title="'+esc(s.name)+'">'+esc(s.name)+'</span>'+
        '<span class="wf-track"><span class="wf-bar" style="left:'+left.toFixed(2)+'%;width:'+w.toFixed(2)+'%;background:'+wfColor(s.name)+'"></span></span>'+
        '<span class="wf-dur">'+durf(s.dur)+'</span></div>';
    });
    return '<div class="wf-head">Step profile - total '+durf(total)+' · '+tl.spans.length+' steps</div>'+rows;
  }
  function spin(label){return '<div class="pending"><span class="sp"></span>'+esc(label)+'</div>';}

  var CHK='<svg class="ic" viewBox="0 0 24 24" fill="none" stroke="#1E8A5A" stroke-width="2.6" stroke-linecap="round" stroke-linejoin="round"><circle cx="12" cy="12" r="10" stroke="#1E8A5A22" stroke-width="2"/><path d="M8 12l2.5 2.5L16 9"/></svg>';
  var CROSS='<svg class="ic" viewBox="0 0 24 24" fill="none" stroke="#C0392B" stroke-width="2.6" stroke-linecap="round" stroke-linejoin="round"><circle cx="12" cy="12" r="10" stroke="#C0392B22" stroke-width="2"/><path d="M15 9l-6 6M9 9l6 6"/></svg>';
  var WARNIC='<svg class="ic" viewBox="0 0 24 24" fill="none" stroke="#B7791F" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round"><path d="M10.9 3.6 1.9 19a1.3 1.3 0 0 0 1.1 2h18a1.3 1.3 0 0 0 1.1-2L13.1 3.6a1.3 1.3 0 0 0-2.2 0z" stroke="#B7791F22" stroke-width="2"/><path d="M12 9.5v4.2M12 17.3h.01"/></svg>';
  // an icon that says what it shows to a screen reader, or one beside words that say it
  function icLabel(svg,label){return svg.replace('<svg ','<svg role="img" aria-label="'+label+'" ');}
  function icHide(svg){return svg.replace('<svg ','<svg aria-hidden="true" focusable="false" ');}
  // a check the run's preset did not run (1.3.1): a grey dash, never a tick
  var SKIPIC='<svg class="ic" viewBox="0 0 24 24" fill="none" stroke="#5F6673" stroke-width="2.4" stroke-linecap="round"><circle cx="12" cy="12" r="10" stroke="#5F667333" stroke-width="2"/><path d="M8 12h8"/></svg>';
  // 3-state check icon: green tick (pass) · amber triangle (warn) · red cross (fail), and a
  // grey dash for a check that did not run (skip). Accepts the string state or a legacy boolean.
  function ckIcon(s){return (s===true||s==='pass')?icLabel(CHK,'Pass'):(s==='warn'?icLabel(WARNIC,'Warning'):(s==='skip'?icLabel(SKIPIC,'Not run'):icLabel(CROSS,'Fail')));}

  function sec(num,title,hint,body){
    return '<section><div class="sec-h"><span class="n">'+num+'</span><h2>'+title+'</h2>'+
      (hint?'<span class="hint">'+esc(hint)+'</span>':'')+'</div>'+body+'</section>';
  }

  /* ---------- histogram ---------- */
  function niceCeil(v){if(v<=0)return 1;var e=Math.pow(10,Math.floor(Math.log10(v))),f=v/e,nf=f<=1?1:f<=1.5?1.5:f<=2?2:f<=3?3:f<=5?5:f<=7.5?7.5:10;return nf*e;}
  function kLab(v){return v>=1000?(Math.round(v/100)/10)+'k':(''+Math.round(v));}
  function histSVG(reads,band,zoom){
    var H=reads.hist||[]; if(!H.length)return spin('waiting for reads');
    var W=520,HT=200,padL=36,padR=8,padB=22,padT=12;
    var xmin=0,xmax=0;
    H.forEach(function(d){if(d[1]>0&&d[0]>xmax)xmax=d[0];});
    xmax=Math.max(xmax+300,1200);
    if(zoom&&band){var wp=Math.max((band[1]-band[0])*0.22,150);xmin=Math.max(0,band[0]-wp);xmax=band[1]+wp;}
    var maxC=0,tot=0,ctot=0;
    H.forEach(function(d){
      if(d[0]>=xmin&&d[0]<=xmax){if(d[1]>maxC)maxC=d[1];tot+=d[1];}
      if(band&&d[0]>=band[0]&&d[0]<=band[1])ctot+=d[1];});
    var yMax=niceCeil(maxC),span=xmax-xmin;
    function xx(v){return padL+((v-xmin)/span)*(W-padL-padR);}
    function yy(c){return padT+(1-c/yMax)*(HT-padT-padB);}
    var bw=Math.max((W-padL-padR)/(span/100)-0.4,0.7),s='';
    // y-axis gridlines + labels (true linear scale)
    for(var i=0;i<=3;i++){var val=yMax*i/3,gy=yy(val);
      s+='<line x1="'+padL+'" y1="'+gy.toFixed(1)+'" x2="'+(W-padR)+'" y2="'+gy.toFixed(1)+'" stroke="#EDF3F1" stroke-width="1"/>';
      s+='<text x="'+(padL-5)+'" y="'+(gy+3).toFixed(1)+'" class="axis" text-anchor="end">'+kLab(val)+'</text>';}
    // full-length window band (behind bars)
    if(band){var b0=xx(Math.max(band[0],xmin)),b1=xx(Math.min(band[1],xmax));
      if(b1>b0)s+='<rect x="'+b0.toFixed(1)+'" y="'+padT+'" width="'+(b1-b0).toFixed(1)+'" height="'+(HT-padB-padT)+'" fill="#0B6E64" opacity="0.09"/>';}
    // bars
    H.forEach(function(d){if(d[0]<xmin||d[0]>xmax||d[1]<=0)return;var y=yy(d[1]);
      s+='<rect x="'+xx(d[0]).toFixed(1)+'" y="'+y.toFixed(1)+'" width="'+bw.toFixed(1)+'" height="'+(HT-padB-y).toFixed(1)+'" fill="'+(d[1]===maxC?'#0B6E64':'#5B9F95')+'"/>';});
    // predicted-size marker
    if(reads.predicted&&reads.predicted>=xmin&&reads.predicted<=xmax){var mx=xx(reads.predicted);
      s+='<line x1="'+mx.toFixed(1)+'" y1="'+(padT-2)+'" x2="'+mx.toFixed(1)+'" y2="'+(HT-padB)+'" stroke="#7A4FB0" stroke-width="2.2" stroke-dasharray="5 3"/>';}
    // expected-size marker (operator approx_size)
    if(reads.expected&&reads.expected>=xmin&&reads.expected<=xmax){var ex=xx(reads.expected);
      s+='<line x1="'+ex.toFixed(1)+'" y1="'+(padT-2)+'" x2="'+ex.toFixed(1)+'" y2="'+(HT-padB)+'" stroke="#A16B1B" stroke-width="2.2"/>';}
    // x ticks
    var step=span<=2500?500:span<=9000?1000:span<=22000?2000:5000,t0=Math.ceil(xmin/step)*step;
    for(var v=t0;v<=xmax;v+=step){s+='<text x="'+xx(v).toFixed(1)+'" y="'+(HT-6)+'" class="axis" text-anchor="middle">'+(v>=1000?(v/1000)+'k':v)+'</text>';}
    s+='<line x1="'+padL+'" y1="'+(HT-padB)+'" x2="'+(W-padR)+'" y2="'+(HT-padB)+'" stroke="#C7D6D2" stroke-width="1"/>';
    var capL=zoom?('Full-length window · '+n(band?ctot:tot)+' reads'):('Read-length distribution · '+n(tot)+' reads');
    return '<div class="chart"><div class="cap"><span>'+capL+'</span><span>bin 100&nbsp;bp</span></div>'+
      '<svg viewBox="0 0 520 200" role="img" aria-label="'+esc('Histogram: '+capL.replace(/ · /g,', ')+' in 100 bp bins'+
        (reads.predicted?', predicted size '+n(reads.predicted)+' bp':'')+(reads.expected?', expected size '+n(reads.expected)+' bp':'')+
        (band?', full-length window '+n(band[0])+' to '+n(band[1])+' bp':''))+'">'+s+'</svg><div class="legend">'+
      '<span><i style="background:var(--accent)"></i> read counts</span>'+
      (reads.predicted?'<span><i style="background:var(--ori)"></i> predicted ('+n(reads.predicted)+'&nbsp;bp)</span>':'')+
      (reads.expected?'<span><i style="background:var(--prom)"></i> expected ('+n(reads.expected)+'&nbsp;bp)</span>':'')+
      (band?'<span><i style="background:#BFDBD6"></i> full-length window</span>':'')+
      '</div></div>';
  }

  /* ---------- circular map ---------- */
  function mapSVG(m,D){
    var L=m.length,F=m.features||[]; if(!L||!F.length)return spin('waiting for annotation');
    var cx=200,cy=200;
    function ang(p){return (p/L)*2*Math.PI-Math.PI/2;}
    function pt(r,a){return [cx+r*Math.cos(a),cy+r*Math.sin(a)];}
    function arc(r,p1,p2,w,col,id){var a1=ang(p1),a2=ang(p2);if(p2<p1)a2+=2*Math.PI;if(a2-a1<0.02)a2=a1+0.02;
      var A=pt(r,a1),B=pt(r,a2),lg=(a2-a1)>Math.PI?1:0;
      return '<path id="'+id+'" class="farc" d="M'+A[0].toFixed(1)+' '+A[1].toFixed(1)+' A'+r+' '+r+' 0 '+lg+' 1 '+B[0].toFixed(1)+' '+B[1].toFixed(1)+'" fill="none" stroke="'+col+'" stroke-width="'+w+'"/>';}
    var s='<circle cx="200" cy="200" r="132" fill="none" stroke="#E4ECEA" stroke-width="13"/>'+
      '<path id="sv-window-arc" fill="none" stroke="#12201E" stroke-opacity="0.55" stroke-width="15" stroke-linecap="butt"/>'+
      '<path id="sv-hit-mark" fill="none" stroke="#0B6E64" stroke-width="2.4" stroke-linecap="round"/>';
    for(var p=0;p<L;p+=Math.max(500,Math.round(L/6/500)*500)){var a=ang(p),o=pt(140,a),i=pt(124,a),lp=pt(150,a);
      s+='<line x1="'+o[0].toFixed(1)+'" y1="'+o[1].toFixed(1)+'" x2="'+i[0].toFixed(1)+'" y2="'+i[1].toFixed(1)+'" stroke="#C7D6D2" stroke-width="1"/>';
      s+='<text x="'+lp[0].toFixed(1)+'" y="'+lp[1].toFixed(1)+'" class="axis" text-anchor="middle" dominant-baseline="middle">'+(p/1000).toFixed(1)+'k</text>';}
    F.forEach(function(f){if(f.s==null||f.e==null)return;var c=C[tkey(f.t)];var r=f.str>0?139:125;s+=arc(r,f.s,f.e,9,c,'feat-'+f._i);});
    // the box grows to fit the labels: on the left they run leftwards from x ~22, and a long
    // name ("AmpR promoter") was cut off at the edge of a fixed 0-400 box
    var bx0=0,bx1=400;
    // Labels on each side are kept at least GAP apart, top to bottom (features close together
    // printed their names over each other), each joined to its feature by a bent line.
    var GAP=12,labs=[];
    F.forEach(function(f){if(f.s==null||f.e==null)return;var a1=ang(f.s),a2=ang(f.e);if(f.e<f.s)a2+=2*Math.PI;var am=(a1+a2)/2;
      var tp=pt(178,am);
      labs.push({f:f,p0:pt(f.str>0?146:130,am),p1:pt(170,am),x:tp[0],y:tp[1],right:Math.cos(am)>=0});});
    [true,false].forEach(function(side){
      var g=labs.filter(function(l){return l.right===side;}).sort(function(a,b){return a.y-b.y;});
      for(var i=1;i<g.length;i++)if(g[i].y<g[i-1].y+GAP)g[i].y=g[i-1].y+GAP;
      var over=g.length?g[g.length-1].y-392:0;                     // ran off the bottom: lift
      if(over>0){g[g.length-1].y-=over;for(var j=g.length-2;j>=0;j--)if(g[j].y>g[j+1].y-GAP)g[j].y=g[j+1].y-GAP;}
    });
    labs.forEach(function(l){var f=l.f,tw=String(f.n||'').length*6.2+6;
      if(l.right)bx1=Math.max(bx1,l.x+tw);else bx0=Math.min(bx0,l.x-tw);
      var ex=l.x+(l.right?-3:3);
      s+='<polyline points="'+l.p0[0].toFixed(1)+','+l.p0[1].toFixed(1)+' '+l.p1[0].toFixed(1)+','+l.p1[1].toFixed(1)+' '+ex.toFixed(1)+','+l.y.toFixed(1)+'" fill="none" stroke="#B9C8C4" stroke-width="1"/>';
      s+='<text id="flbl-'+f._i+'" x="'+l.x.toFixed(1)+'" y="'+l.y.toFixed(1)+'" text-anchor="'+(l.right?'start':'end')+'" dominant-baseline="middle" font-size="10.5" font-family="'+FONT.replace(/"/g,"'")+'" fill="#20302E" font-weight="500">'+esc(f.n)+'</text>';});
    // each difference from the reference, as a mark inside the ring (click: its reads)
    var vfd=(D&&D.verification&&D.verification.has_reference&&D.verification.differences)||[];
    vfd.forEach(function(d){if(!d.plasmid_pos)return;var a=ang(d.plasmid_pos-0.5),p0=pt(103,a),p1=pt(117,a);
      var col=d.kind==='SNP'?'#C0392B':'#B7791F';
      s+='<g class="dmark" onclick="pvGoto('+(d.plasmid_pos-1)+',1)"><title>'+esc('Base '+n(d.plasmid_pos)+': '+d.change)+'</title>'+
        '<line x1="'+p0[0].toFixed(1)+'" y1="'+p0[1].toFixed(1)+'" x2="'+p1[0].toFixed(1)+'" y2="'+p1[1].toFixed(1)+'" stroke="'+col+'" stroke-width="2.6" stroke-linecap="round"/>'+
        '<circle cx="'+p0[0].toFixed(1)+'" cy="'+p0[1].toFixed(1)+'" r="3.4" fill="'+col+'"/></g>';});
    s+='<text x="200" y="194" text-anchor="middle" font-size="15" font-weight="650" fill="#12201E">'+n(L)+' bp</text>';
    s+='<text x="200" y="213" text-anchor="middle" font-size="10.5" fill="#5C6E6B" letter-spacing="0.05em">CIRCULAR</text>';
    var pad=Math.max(-bx0,bx1-400);                    // symmetric, so the circle stays centred
    var nf=F.filter(function(f){return f.s!=null;}).length;
    var mlab='Plasmid map: '+n(L)+' bp circular, '+nf+' feature'+(nf===1?'':'s')+' (listed in the table below)'+
      (D&&D.verification&&D.verification.has_reference?', '+vfd.length+' difference'+(vfd.length===1?'':'s')+' from the reference':'');
    return '<svg class="pmap" viewBox="'+(-pad).toFixed(0)+' 0 '+(400+2*pad).toFixed(0)+' 400" role="img" aria-label="'+esc(mlab)+'">'+s+'</svg>';
  }

  function ftable(m){
    var F=(m.features||[]).slice().filter(function(f){return f.s!=null;}).sort(function(a,b){return a.s-b.s;});
    if(!F.length)return spin('waiting for annotation');
    var r='<table class="ftbl"><thead><tr><th>Feature</th><th>Type</th><th style="text-align:right">Position</th><th style="text-align:right">Length</th><th style="text-align:right">Match</th><th style="text-align:right">Identity</th></tr></thead><tbody>';
    F.forEach(function(f){var c=C[tkey(f.t)];
      var bp=(f.bp!=null?n(f.bp)+'&nbsp;bp':(f.s!=null&&f.e!=null?n(Math.abs(f.e-f.s)+1)+'&nbsp;bp':'-'));
      var ml=(p2(f.ml)!=null?p2(f.ml)+'%':'-');
      var desc=f.desc?'<div class="fdesc" id="fdesc-'+f._i+'">'+esc(f.desc)+'</div>':'';
      // pLannotate's start is 0-based and its end exclusive (lacZα 5,050-5,094 is 44 bp)
      var flen=(f.e>=f.s)?Math.max(1,f.e-f.s):(m.length-f.s+f.e);
      // the name is a button, so the row can be reached and used from the keyboard too
      var go='pvGoto('+f.s+','+flen+')';
      r+='<tr id="frow-'+f._i+'" onmouseover="hl('+f._i+',1)" onmouseout="hl('+f._i+',0)" onclick="'+go+'" title="Show its reads"><td class="fname">'+
        '<button type="button" class="golink" id="fgo-'+f._i+'" onclick="event.stopPropagation();'+go+'" onfocus="hl('+f._i+',1)" onblur="hl('+f._i+',0)"><span class="swatch" style="background:'+c+'"></span>'+esc(f.n)+'</button>'+desc+'</td>'+
        '<td style="color:var(--muted)">'+esc(f.t)+'</td>'+
        '<td style="text-align:right"><span class="strand">'+(f.str>0?'▸':'◂')+'</span> '+n(f.s)+'–'+n(f.e)+'</td>'+
        '<td style="text-align:right">'+bp+'</td>'+
        '<td style="text-align:right">'+ml+'</td>'+
        '<td style="text-align:right">'+(p2(f.id)!=null?p2(f.id):esc(f.id))+'%</td></tr>';});
    return r+'</tbody></table>';
  }

  /* ---------- consensus agreement (read-anchored) ---------- */
  function agreementSVG(rf){
    var T=rf.track||[]; if(!T.length)return spin('waiting for read consensus');
    var W=520,H=180,padL=36,padR=8,padB=22,padT=12;
    var L=rf.length||(T[T.length-1][0]||1);
    function xx(p){return padL+(p/L)*(W-padL-padR);}
    function ya(a){return padT+(1-a)*(H-padT-padB);}          // 0..1 agreement
    var s='';
    [1,0.9,0.7,0.5].forEach(function(v){var gy=ya(v);
      s+='<line x1="'+padL+'" y1="'+gy.toFixed(1)+'" x2="'+(W-padR)+'" y2="'+gy.toFixed(1)+'" stroke="#EDF3F1" stroke-width="1"/>';
      s+='<text x="'+(padL-5)+'" y="'+(gy+3).toFixed(1)+'" class="axis" text-anchor="end">'+(v*100).toFixed(0)+'%</text>';});
    // read depth (how many reads cover each base) - faint line on a secondary scale
    var maxD=1; T.forEach(function(t){if(t[1]>maxD)maxD=t[1];});
    function yd(v){return padT+(1-v/maxD)*(H-padT-padB);}
    var dp=T.map(function(t){return [xx(t[0]),yd(t[1])];});
    if(dp.length){var dd='M'+dp[0][0].toFixed(1)+' '+dp[0][1].toFixed(1)+' ';
      dp.forEach(function(p){dd+='L'+p[0].toFixed(1)+' '+p[1].toFixed(1)+' ';});
      s+='<path d="'+dd+'" fill="none" stroke="#5B9F95" stroke-width="1" opacity="0.8"/>';
      s+='<text x="'+(W-padR)+'" y="'+(padT+3)+'" class="axis" text-anchor="end">'+n(maxD)+'&nbsp;reads</text>';}
    // agreement (main) - how many reads agree with the consensus base, as a fraction
    var pts=[]; T.forEach(function(t){if(t[2]!=null)pts.push([xx(t[0]),ya(t[2])]);});
    if(pts.length){
      var d='M'+pts[0][0].toFixed(1)+' '+(H-padB)+' ';
      pts.forEach(function(p){d+='L'+p[0].toFixed(1)+' '+p[1].toFixed(1)+' ';});
      d+='L'+pts[pts.length-1][0].toFixed(1)+' '+(H-padB)+' Z';
      s+='<path d="'+d+'" fill="#0B6E64" opacity="0.13"/>';
      var dl='M'+pts[0][0].toFixed(1)+' '+pts[0][1].toFixed(1)+' ';
      pts.forEach(function(p){dl+='L'+p[0].toFixed(1)+' '+p[1].toFixed(1)+' ';});
      s+='<path d="'+dl+'" fill="none" stroke="#0B6E64" stroke-width="1.4"/>';
    }
    T.forEach(function(t){if(t[2]!=null&&t[2]<0.7)s+='<circle cx="'+xx(t[0]).toFixed(1)+'" cy="'+ya(t[2]).toFixed(1)+'" r="2.3" fill="#C0392B"/>';});
    var gy=ya(0.7); s+='<line x1="'+padL+'" y1="'+gy.toFixed(1)+'" x2="'+(W-padR)+'" y2="'+gy.toFixed(1)+'" stroke="#A16B1B" stroke-width="1.1" stroke-dasharray="5 3"/>';
    var step=L<=3000?500:L<=9000?1000:2000;
    for(var v=0;v<=L;v+=step){s+='<text x="'+xx(v).toFixed(1)+'" y="'+(H-6)+'" class="axis" text-anchor="middle">'+(v>=1000?(v/1000)+'k':v)+'</text>';}
    s+='<line x1="'+padL+'" y1="'+(H-padB)+'" x2="'+(W-padR)+'" y2="'+(H-padB)+'" stroke="#C7D6D2" stroke-width="1"/>';
    return '<div class="chart"><div class="cap"><span>Per-base agreement of '+n(rf.reads_used)+' reads with the consensus</span><span>mean '+(rf.mean_agreement!=null?(rf.mean_agreement*100).toFixed(1)+'%':'-')+'</span></div>'+
      '<svg viewBox="0 0 520 180" role="img" aria-label="'+esc('Chart: per-base agreement of '+n(rf.reads_used)+' reads with the consensus, mean '+
        (rf.mean_agreement!=null?(rf.mean_agreement*100).toFixed(1)+'%':'-')+
        (rf.min_agreement!=null?', lowest '+(rf.min_agreement*100).toFixed(1)+'%':'')+', '+
        (function(){var k=T.filter(function(t){return t[2]!=null&&t[2]<0.7;}).length;return k?n(k)+' plotted point'+(k===1?'':'s')+' below the 70% floor':'none below the 70% floor';})())+'">'+s+'</svg><div class="legend">'+
      '<span><i style="background:var(--accent)"></i> reads agreeing (%)</span>'+
      '<span><i style="background:#5B9F95"></i> read depth</span>'+
      '<span><i style="background:var(--prom)"></i> 70% floor</span>'+
      '<span><i style="background:var(--fail)"></i> low-support base</span></div></div>';
  }

  /* ---------- base-support viewer (pileup vs the final sequence) ---------- */
  function svCol(ch){return {A:'#288543',C:'#246C97',G:'#141414',T:'#C0392B'}[ch]||'#6C7976';}
  var SV_DETAIL=420;                                    // widest span (bp) that still shows peaks+letters
  var SV_DEFAULT=50;                                    // span (bp) shown on load / reset
  var SV_HINT='<span class="sv-inspect-hint">Click a base, or use the arrow keys in the read support, to see its per-read A/C/G/T counts.</span>';
  function svSmooth(pts,f){                              // Catmull-Rom → Bézier: passes through
    if(!pts.length)return '';                           // every point, just rounds the joins (f
    if(pts.length<3)return 'M'+pts.map(function(p){return p[0].toFixed(1)+' '+p[1].toFixed(1);}).join(' L');
    f=f||0.4;                                            // small f = miniscule smoothing
    var d='M'+pts[0][0].toFixed(1)+' '+pts[0][1].toFixed(1);
    for(var i=0;i<pts.length-1;i++){var p0=pts[i-1]||pts[i],p1=pts[i],p2=pts[i+1],p3=pts[i+2]||p2;
      var c1x=p1[0]+(p2[0]-p0[0])/6*f,c1y=p1[1]+(p2[1]-p0[1])/6*f;
      var c2x=p2[0]-(p3[0]-p1[0])/6*f,c2y=p2[1]-(p3[1]-p1[1])/6*f;
      d+=' C'+c1x.toFixed(1)+' '+c1y.toFixed(1)+' '+c2x.toFixed(1)+' '+c2y.toFixed(1)+' '+p2[0].toFixed(1)+' '+p2[1].toFixed(1);}
    return d;
  }
  function supportViewer(D){
    var sup=D.support||{};
    if(!sup.ready||!sup.length)return '';
    var md=(sup.mean_depth!=null)?sup.mean_depth:(sup.dep&&sup.dep.length?Math.round(sup.dep.reduce(function(a,b){return a+b;},0)/sup.dep.length):null);
    var info=(sup.reads_used!=null?(n(sup.reads_used)+(sup.reads_total?' / '+n(sup.reads_total):'')+' reads'):'')+
             (md!=null?(sup.reads_used!=null?' · ':'')+Math.round(md)+'× avg depth':'');
    var sampled=(sup.reads_sampled!=null&&sup.reads_total!=null&&sup.reads_sampled<sup.reads_total);
    if(sampled)info=n(sup.reads_used)+' of '+n(sup.reads_sampled)+' sampled reads aligned ('+n(sup.reads_total)+' in total)'+
      (md!=null?' · '+Math.round(md)+'× avg depth':'');
    var note=sampled?'<div class="sv-note">Showing an even sample of <b>'+n(sup.reads_sampled)+'</b> of <b>'+
      n(sup.reads_total)+'</b> reads (spread across the whole run, thinned to about '+
      n(Math.round(sup.max_depth||0))+'× depth), not every read. The sequence is built from all reads; the read checks use this sample.</div>':'';
    return '<div class="sv"><div class="sv-bar"><span class="sv-title">Read support · per-base</span>'+
      (info?'<span class="sv-info">'+info+'</span>':'')+
      '<span class="sv-pos" id="sv-pos"></span><span class="sv-sp"></span>'+
      '<form class="sv-find" onsubmit="pvFind(this.q.value);return false" role="search"><input name="q" id="sv-q" placeholder="Go to a position or sequence" aria-label="Go to a position or a sequence" autocomplete="off" spellcheck="false" oninput="pvFindLive(this.value)" onkeydown="if(event.key===\'Escape\'){this.value=\'\';pvFind(\'\');}">'+
      '<button type="button" id="sv-prev" title="Previous match" aria-label="Previous match" disabled onclick="pvFind(document.getElementById(\'sv-q\').value,-1)">&lsaquo;</button><button type="button" id="sv-next" title="Next match" aria-label="Next match" disabled onclick="pvFind(document.getElementById(\'sv-q\').value,1)">&rsaquo;</button></form>'+
      '<span class="sv-qinfo" id="sv-qinfo" role="status" aria-live="polite"></span>'+
      '<button type="button" title="Zoom out" aria-label="Zoom out" onclick="svZoom(0.5)">&minus;</button>'+
      '<button type="button" title="Zoom in" aria-label="Zoom in" onclick="svZoom(2)">+</button>'+
      '<button type="button" onclick="svReset()">Reset</button></div>'+
      note+
      '<svg id="sv-svg" viewBox="0 0 900 200" preserveAspectRatio="xMidYMid meet" tabindex="0" role="application" '+
        'aria-roledescription="read support viewer" aria-describedby="sv-pos" aria-label="Read support. Left and Right arrows move one base, '+
        'Shift with an arrow pans, + and - zoom, Home and End jump to the ends."></svg>'+
      '<div class="sv-inspect" id="sv-inspect" aria-live="polite" aria-atomic="true">'+SV_HINT+'</div>'+
      '<div class="sv-legend"><span><i style="background:'+svCol('A')+'"></i>A</span>'+
      '<span><i style="background:'+svCol('C')+'"></i>C</span><span><i style="background:'+svCol('G')+'"></i>G</span>'+
      '<span><i style="background:'+svCol('T')+'"></i>T</span>'+
      '<span><i class="sv-md-i"></i>Medaka&#8209;corrected base</span>'+
      (refTrack(D)?'<span><i style="background:#687975"></i>reference: <i class="sv-refdiff-i"></i>its base where it differs, <i class="sv-refgap-i"></i>a base only one of the two has (- in the other)</span>':'')+
      '<span class="sv-hint">click a base · scroll to zoom · drag to pan · arrow keys move, + and - zoom</span></div></div>';
  }
  // The reference, base by base against the plasmid, for the read support's grey line: the
  // stretch it was compared over, its base at each substitution, the plasmid bases an
  // insertion adds (absent from it) and the bases a deletion lacks (after the base they
  // follow), with the difference itself for the reads' share and the details on a click.
  function refTrack(D){
    var vf=D.verification||{},R=D.reference||{};
    if(!vf.has_reference||!R.plasmid_span||R.plasmid_span.length!==2)return null;
    var t={span:[R.plasmid_span[0]-1,R.plasmid_span[1]-1],sub:{},gap:{},del:{},deld:{},name:R.name||'reference'};
    (vf.differences||[]).forEach(function(d){if(!d.plasmid_pos)return;var i=d.plasmid_pos-1;
      if(d.kind==='SNP')t.sub[i]=d.design||'?';
      else if(d.kind==='INS'){var k=(d.plasmid||'').length||1;for(var j=0;j<k;j++)t.gap[i+j]=1;}
      else if(d.kind==='DEL'){t.del[i]=d.design||'';t.deld[i]=d;}});
    return t;
  }
  function svShare(v){return (v*100).toFixed(1).replace(/\.0$/,'')+'%';}
  function refCovers(t,q){var a=t.span[0],b=t.span[1];return a<=b?(q>=a&&q<=b):(q>=a||q<=b);}
  function svZoomAt(f,center){
    var st=window.__sv; if(!st)return;
    var span=st.win[1]-st.win[0], ns=Math.max(24,Math.min(st.L,Math.round(span/f)));
    var frac=span?((center-st.win[0])/span):0.5, s=Math.round(center-ns*frac);
    s=Math.max(0,Math.min(st.L-ns,s)); st.win=[s,s+ns]; window.svDraw();
  }
  window.svZoom=function(f){var st=window.__sv;if(st)svZoomAt(f,(st.win[0]+st.win[1])/2);};
  function svCalm(){return !!(window.matchMedia&&window.matchMedia('(prefers-reduced-motion: reduce)').matches);}
  // One base on from cur ([q,k]: base q, or with k the k-th of the reference's bases missing
  // after it, which have columns of their own when zoomed in), d=1 to the right, -1 to the left.
  function svStep(st,cur,d){
    var R=st.ref,detail=(st.win[1]-st.win[0])<=SV_DETAIL,q=cur[0],k=cur[1];
    function gap(i){return (detail&&R&&R.del[i]!=null)?(R.del[i]||'?').length:0;}
    if(d>0){var nk=k==null?0:k+1;if(nk<gap(q))return [q,nk];return q+1<st.L?[q+1,null]:cur;}
    if(k!=null)return k>0?[q,k-1]:[q,null];
    if(q<1)return cur;
    var m=gap(q-1);return [q-1,m?m-1:null];
  }
  // The read support from the keyboard: Left and Right move the cursor a base (the view
  // follows it), Shift with an arrow pans a tenth of the view, + and - zoom around the cursor,
  // Home and End go to the first and last base. The cursor's counts show below, as a click's.
  function svKey(ev){
    var st=window.__sv,k=ev.key; if(!st||ev.altKey||ev.ctrlKey||ev.metaKey)return;
    var span=st.win[1]-st.win[0],cur=st.cur||[st.win[0],null];
    function clampS(v){return Math.max(0,Math.min(st.L-span,v));}
    if(k==='ArrowRight'||k==='ArrowLeft'){var d=k==='ArrowRight'?1:-1;
      if(ev.shiftKey){var s2=clampS(st.win[0]+d*Math.max(1,Math.round(span/10)));st.win=[s2,s2+span];
        if(cur[0]<s2||cur[0]>=s2+span)cur=[Math.max(s2,Math.min(s2+span-1,cur[0])),null];}
      else if(st.cur)cur=svStep(st,cur,d);}                 // the first press shows the first base in view
    else if(k==='Home')cur=[0,null];
    else if(k==='End')cur=[st.L-1,null];
    else if(k==='+'||k==='='||k==='-'||k==='_'){st.cur=cur;svZoomAt((k==='-'||k==='_')?0.5:2,cur[0]+0.5);span=st.win[1]-st.win[0];}
    else return;
    ev.preventDefault();
    st.cur=cur;
    if(cur[0]<st.win[0]||cur[0]>=st.win[1]){var s3=clampS(cur[0]<st.win[0]?cur[0]:cur[0]-span+1);st.win=[s3,s3+span];}
    window.svDraw();window.svInspectAt(cur[0],cur[1]);
  }
  window.svReset=function(){var st=window.__sv;if(st){st.win=[0,Math.min(st.L,SV_DEFAULT)];window.svDraw();}};
  window.svArc=function(s,e,L){                       // darken the current window on the map ring
    var el=document.getElementById('sv-window-arc'); if(!el)return;
    if(e-s>=L){el.setAttribute('d','');return;}
    var cx=200,cy=200,r=132;
    function ang(p){return (p/L)*2*Math.PI-Math.PI/2;}
    function pt(a){return [cx+r*Math.cos(a),cy+r*Math.sin(a)];}
    var a1=ang(s),a2=ang(e); if(a2<a1)a2+=2*Math.PI;
    var big=(a2-a1)>Math.PI?1:0,p1=pt(a1),p2=pt(a2);
    el.setAttribute('d','M'+p1[0].toFixed(1)+' '+p1[1].toFixed(1)+' A'+r+' '+r+' 0 '+big+' 1 '+p2[0].toFixed(1)+' '+p2[1].toFixed(1));
  };
  window.svDraw=function(){
    var st=window.__sv; if(!st)return;
    var svg=document.getElementById('sv-svg'); if(!svg)return;
    var L=st.L,s=st.win[0],e=st.win[1],span=Math.max(1,e-s);
    var W=900,padL=46,padR=14,pw=W-padL-padR;
    var Aa=st.a,Cc=st.c,Gg=st.g,Tt=st.t,DEP=st.dep,SEQ=st.seq;
    var detail=span<=SV_DETAIL;                         // per-base peaks + letters + line graph
    var RT=st.ref;                                      // the reference's grey line, if any
    // Zoomed in, a deletion against the reference opens a column per base the reference has
    // there, after the base it follows, as an alignment does. COLS maps each column drawn to
    // [q], delivered base q, or [q,k], the reference's k-th base after it; CI maps q to its
    // column. Positions everywhere else (the ruler, a click, search, panning) stay delivered.
    var COLS=null,CI=null;
    if(detail&&RT){COLS=[];CI={};
      for(var qd=s;qd<e;qd++){CI[qd]=COLS.length;COLS.push([qd]);
        if(RT.del[qd]!=null)for(var kd=0;kd<(RT.del[qd]||'?').length;kd++)COLS.push([qd,kd]);}}
    st.cols=COLS;
    var ncol=COLS?COLS.length:span;
    function xc(c){return padL+(c/ncol)*pw;}           // a column (from the left) -> x
    function xx(p){if(!COLS)return padL+((p-s)/span)*pw; // a delivered position -> x
      var b=Math.floor(p);return b<s?xc(0):b>=e?xc(ncol):xc(CI[b]+(p-b));}
    function xe(p){return (COLS&&p>s&&p<=e)?xc(CI[p-1]+1):xx(p);}  // just after base p-1, before a gap
    var H=detail?(RT?122:110):(RT?78:70);               // detail ~half height · overview short
    svg.setAttribute('viewBox','0 0 900 '+H);
    var rulerY=detail?9:11, letterY=20, refY=detail?33:47,
        ln0=detail?(RT?38:26):18, ln1=detail?(RT?100:88):42,
        ft0=detail?(RT?106:94):(RT?54:46), ft1=detail?(RT?120:108):(RT?70:62);
    var o='';
    if(detail){
      // Sanger-style chromatogram: ALL four base channels drawn as continuous smoothed traces
      // with a light fill under each - the tallest at each position is the called base. Letters
      // on top. (Like a real Sanger read: every channel present, not just the consensus.)
      function yt(fr){return ln1-Math.min(1,fr)*(ln1-ln0);}
      // a light band down the column at each difference from the reference, behind the
      // traces, so the position stands out in them too: red at a substitution, amber over an
      // insertion's bases and over a deletion's columns
      if(RT){var cw0=pw/ncol,cy0=rulerY+3,ch0=ln1-cy0;
        for(var qc=s;qc<e;qc++){
          if(RT.del[qc]!=null)o+='<rect class="sv-refcol gap" x="'+xe(qc+1).toFixed(1)+'" y="'+cy0+'" width="'+(cw0*(RT.del[qc]||'?').length).toFixed(1)+'" height="'+ch0+'"/>';
          if(!refCovers(RT,qc))continue;
          if(RT.sub[qc]||RT.gap[qc])o+='<rect class="sv-refcol'+(RT.gap[qc]?' gap':'')+'" x="'+xx(qc).toFixed(1)+'" y="'+cy0+'" width="'+cw0.toFixed(1)+'" height="'+ch0+'"/>';}}
      [0,0.5,1].forEach(function(v){var y=yt(v);
        o+='<line x1="'+padL+'" y1="'+y.toFixed(1)+'" x2="'+(W-padR)+'" y2="'+y.toFixed(1)+'" stroke="#EDF3F1"/>';
        o+='<text x="'+(padL-5)+'" y="'+(y+3).toFixed(1)+'" class="axis" text-anchor="end">'+(v*100)+'%</text>';});
      // (a deletion's columns have no read base: every trace drops to the floor across them)
      var lfs=Math.max(3,Math.min(11,pw/ncol*1.6)), chan={A:Aa,C:Cc,G:Gg,T:Tt};
      ['A','C','G','T'].forEach(function(b){var arr=chan[b],pts=[];
        for(var c=0;c<ncol;c++){var q=COLS?COLS[c][0]:s+c,d=(COLS&&COLS[c].length>1)?0:(DEP[q]||0);
          pts.push([xc(c+0.5),yt(d?arr[q]/d:0)]);}
        if(pts.length<2)return;
        var dl=svSmooth(pts,0.5);
        o+='<path d="'+dl+' L'+pts[pts.length-1][0].toFixed(1)+' '+ln1+' L'+pts[0][0].toFixed(1)+' '+ln1+' Z" fill="'+svCol(b)+'" opacity="0.13"/>';
        o+='<path d="'+dl+'" fill="none" stroke="'+svCol(b)+'" stroke-width="1.2" opacity="0.9"/>';});
      for(var c2=0;c2<ncol;c2++){var ch2=(COLS&&COLS[c2].length>1)?'-':SEQ[COLS?COLS[c2][0]:s+c2];
        o+='<text x="'+xc(c2+0.5).toFixed(1)+'" y="'+letterY+'" text-anchor="middle" font-size="'+lfs.toFixed(1)+'" font-family="'+FONT.replace(/"/g,"'")+'" font-weight="600" fill="'+svCol(ch2)+'">'+esc(ch2)+'</text>';}
      // Flag Medaka-corrected bases (a small triangle under the letter) without needing a click.
      if(st.md)for(var qm=s;qm<e;qm++)if(st.md[qm]){var xm=xx(qm+0.5);
        o+='<path class="sv-mdmark" d="M'+(xm-3).toFixed(1)+' 25 L'+(xm+3).toFixed(1)+' 25 L'+xm.toFixed(1)+' 21 Z"/>';}
      // the reference under the called bases: grey where it agrees, its own base in white on
      // a red box at a substitution, a white dash on an amber box where the plasmid has bases
      // it lacks, and its bases in white on amber boxes in a deletion's columns, with the
      // share of reads as here (the deletion) over them
      if(RT){o+='<text x="'+(padL-5)+'" y="'+refY+'" class="axis" text-anchor="end">ref</text>';
        var rfs=Math.max(3,Math.min(10,pw/ncol*1.45)),bw=Math.max(4,pw/ncol*0.9),ff=FONT.replace(/"/g,"'");
        function refBase(x,rb,rc,box){
          if(box)o+='<rect class="'+box+'" x="'+(x-bw/2).toFixed(1)+'" y="'+(refY-9)+'" width="'+bw.toFixed(1)+'" height="11" rx="2"/>';
          o+='<text x="'+x.toFixed(1)+'" y="'+refY+'" text-anchor="middle" font-size="'+rfs.toFixed(1)+'" font-family="'+ff+'" font-weight="'+(box?'700':'500')+'" fill="'+rc+'">'+esc(rb)+'</text>';}
        for(var qr=s;qr<e;qr++){
          if(refCovers(RT,qr)){
            if(RT.gap[qr])refBase(xx(qr+0.5),'-','#fff','sv-refgap');
            else if(RT.sub[qr])refBase(xx(qr+0.5),RT.sub[qr],'#fff','sv-refdiff');
            else refBase(xx(qr+0.5),SEQ[qr],'#687975','');}
          if(RT.del[qr]!=null){var db=RT.del[qr]||'?',dd=RT.deld[qr]||{},c0=CI[qr]+1;
            for(var kr=0;kr<db.length;kr++)refBase(xc(c0+kr+0.5),db.charAt(kr),'#fff','sv-refdel');
            var tip=(RT.del[qr]||'Bases')+' in the reference, missing here after base '+n(qr+1)+
              (dd.plasmid_share!=null?': '+(dd.plasmid_share*100).toFixed(1)+'% of reads as here, '+(dd.reference_share!=null?(dd.reference_share*100).toFixed(1)+'%':'-')+' as the reference':'');
            var gx=(xc(c0)+xc(c0+db.length))/2,lab=dd.plasmid_share!=null?svShare(dd.plasmid_share):'',lw=lab.length*5.6+6;
            o+='<g class="sv-delshare"><title>'+esc(tip)+'</title><rect x="'+xc(c0).toFixed(1)+'" y="'+(rulerY+3)+'" width="'+(xc(c0+db.length)-xc(c0)).toFixed(1)+'" height="'+(ln1-rulerY-3)+'" fill="transparent"/>'+
              (lab?'<rect class="sv-delshare-bg" x="'+(gx-lw/2).toFixed(1)+'" y="'+(ln0+2)+'" width="'+lw.toFixed(1)+'" height="12" rx="2"/>'+
                '<text x="'+gx.toFixed(1)+'" y="'+(ln0+11)+'" text-anchor="middle" font-size="9.5" font-family="'+ff+'" font-weight="700">'+esc(lab)+'</text>':'')+'</g>';}}}
    } else {
      // zoomed-out: Geneious-style sequence track. While bases are still wide enough, draw the
      // consensus as solid colour blocks (each base its own colour, no stacking); once they'd
      // be sub-pixel, collapse to a single black line. Annotation sits below either way.
      var cw=pw/span, by0=ln0+1, bh=ln1-ln0;
      if(cw>=0.55){
        for(var p2=s;p2<e;p2++)o+='<rect x="'+xx(p2).toFixed(2)+'" y="'+by0+'" width="'+Math.max(0.5,cw).toFixed(2)+'" height="'+bh+'" fill="'+svCol(SEQ[p2])+'"/>';
      } else {
        var my=by0+bh/2;
        o+='<line x1="'+padL+'" y1="'+my.toFixed(1)+'" x2="'+(W-padR)+'" y2="'+my.toFixed(1)+'" stroke="#141414" stroke-width="1.6"/>';
      }
      // Medaka-corrected bases as thin ticks over the track, so they stay visible when zoomed out.
      if(st.md)for(var pm=s;pm<e;pm++)if(st.md[pm]){var xt=xx(pm+0.5);
        o+='<rect class="sv-mdmark" x="'+(xt-0.5).toFixed(2)+'" y="'+(by0-2).toFixed(1)+'" width="1" height="'+(bh+4).toFixed(1)+'"/>';}
      // the reference as a thin line where it was compared, with a tick at each difference
      if(RT){o+='<text x="'+(padL-5)+'" y="'+(refY+3)+'" class="axis" text-anchor="end">ref</text>';
        var runA=-1;
        for(var qo=s;qo<=e;qo++){var inR=qo<e&&refCovers(RT,qo);
          if(inR&&runA<0)runA=qo;
          if(!inR&&runA>=0){o+='<line x1="'+xx(runA).toFixed(1)+'" y1="'+refY+'" x2="'+xx(qo).toFixed(1)+'" y2="'+refY+'" stroke="#687975" stroke-width="3" stroke-linecap="round"/>';runA=-1;}}
        [['sub','#C0392B'],['gap','#B7791F'],['del','#B7791F']].forEach(function(kc){
          Object.keys(RT[kc[0]]).forEach(function(k){var q=+k;if(q<s||q>=e)return;var xk=xx(q+0.5);
            o+='<line x1="'+xk.toFixed(1)+'" y1="'+(refY-5)+'" x2="'+xk.toFixed(1)+'" y2="'+(refY+5)+'" stroke="'+kc[1]+'" stroke-width="2"/>';});});}
    }
    var ts=span<=60?10:span<=200?50:span<=1000?200:span<=4000?1000:span<=12000?2000:5000,t0=Math.ceil(s/ts)*ts;
    for(var v=t0;v<e;v+=ts){var xv=xe(v);
      o+='<line x1="'+xv.toFixed(1)+'" y1="'+(rulerY+2)+'" x2="'+xv.toFixed(1)+'" y2="'+(rulerY+7)+'" stroke="#C7D6D2"/>';
      o+='<text x="'+xv.toFixed(1)+'" y="'+rulerY+'" class="axis" text-anchor="middle">'+(v>=1000?(v/1000)+'k':v)+'</text>';}
    // Features are in the MAP's coordinate length; scale them so their FRACTION matches the
    // circular map exactly (viewer axis = support length), and split any feature that wraps
    // the origin (f.e < f.s) into two segments so it isn't drawn as one giant bar.
    var mapL=st.mapL||L, sc=mapL?L/mapL:1;
    function svFeat(lo,hi,col,nm){var a1=Math.max(s,lo*sc),a2=Math.min(e,hi*sc);if(a2<=a1)return;
      var x1=xx(a1),x2=xx(a2);
      o+='<rect x="'+x1.toFixed(1)+'" y="'+ft0+'" width="'+Math.max(1,x2-x1).toFixed(1)+'" height="'+(ft1-ft0)+'" rx="3" fill="'+col+'"/>';
      if(x2-x1>44)o+='<text x="'+((x1+x2)/2).toFixed(1)+'" y="'+((ft0+ft1)/2+3).toFixed(1)+'" text-anchor="middle" font-size="9.5" font-family="'+FONT.replace(/"/g,"'")+'" fill="#fff">'+esc(nm)+'</text>';}
    (st.feats||[]).forEach(function(f){if(f.s==null||f.e==null)return;var col=C[tkey(f.t)];
      if(f.e>=f.s){svFeat(f.s,f.e,col,f.n);}else{svFeat(f.s,mapL,col,f.n);svFeat(0,f.e,col,f.n);}});
    // the bases a search, a difference or the map moved the viewer to
    if(st.hl&&st.hl[1]>s&&st.hl[0]<e){var h0=xx(Math.max(s,st.hl[0])),h1=xe(Math.min(e,st.hl[1]));
      o='<rect class="sv-hl" x="'+h0.toFixed(1)+'" y="'+(rulerY+3)+'" width="'+Math.max(2,h1-h0).toFixed(1)+'" height="'+(ft0-rulerY-4)+'" rx="2"/>'+o;}
    // the base the arrow keys (or a click) are on, the one whose counts are shown
    var cu=st.cur;
    if(cu&&cu[0]>=s&&cu[0]<e){var cx0,cx1;
      if(COLS&&cu[1]!=null&&RT&&RT.del[cu[0]]!=null){cx0=xc(CI[cu[0]]+1+cu[1]);cx1=xc(CI[cu[0]]+2+cu[1]);}
      else{cx0=xx(cu[0]);cx1=xe(cu[0]+1);}
      var cw1=Math.max(2,cx1-cx0),cm=(cx0+cx1)/2;
      o+='<rect class="sv-cur" x="'+(cm-cw1/2).toFixed(1)+'" y="'+(rulerY+2)+'" width="'+cw1.toFixed(1)+'" height="'+(ft1-rulerY-1)+'" rx="2"/>';}
    svg.innerHTML=o;
    var hm=document.getElementById('sv-hit-mark');
    if(hm){if(st.hl){var a=(((st.hl[0]+st.hl[1])/2)/L)*2*Math.PI-Math.PI/2,r0=112,r1=150;
        hm.setAttribute('d','M'+(200+r0*Math.cos(a)).toFixed(1)+' '+(200+r0*Math.sin(a)).toFixed(1)+' L'+(200+r1*Math.cos(a)).toFixed(1)+' '+(200+r1*Math.sin(a)).toFixed(1));}
      else hm.setAttribute('d','');}
    var pe=document.getElementById('sv-pos');
    if(pe)pe.textContent=(span>=L?'whole plasmid · '+n(L)+' bp':n(s+1)+'–'+n(e)+' bp');
    window.svArc(s,e,L);
  };
  // click a base -> its per-read A/C/G/T counts (the base under the pointer, by column when
  // zoomed in, where a deletion's columns are the reference's bases after base q)
  window.svInspect=function(clientX){
    var st=window.__sv,svg=document.getElementById('sv-svg');
    if(!st||!svg)return;
    var r=svg.getBoundingClientRect(),padL=46,padR=14,pw=900-padL-padR,span=st.win[1]-st.win[0];
    var xsvg=((clientX-r.left)/r.width)*900,q=Math.floor(st.win[0]+((xsvg-padL)/pw)*span),k=null;
    if(st.cols){var c=Math.floor(((xsvg-padL)/pw)*st.cols.length),col=st.cols[c];  // zoomed in: by column
      q=col?col[0]:-1;if(col&&col.length>1)k=col[1];}
    if(q>=0&&q<st.L){st.cur=[q,k];window.svDraw();}
    window.svInspectAt(q,k);
  };
  // the counts at base q (0-based), or with k the k-th of the reference's bases missing after
  // it; anything outside the plasmid puts the hint back
  window.svInspectAt=function(q,k){
    var st=window.__sv,box=document.getElementById('sv-inspect');
    if(!st||!box)return;
    if(q==null||q<0||q>=st.L){box.innerHTML=SV_HINT;return;}
    if(k!=null&&st.ref&&st.ref.del[q]!=null){var R0=st.ref,dd=R0.deld[q]||{};   // a deletion's column
      box.innerHTML='<b>After position '+n(q+1)+'</b> · the reference has <b>'+esc(R0.del[q]||'bases')+'</b> here, missing from this plasmid'+
        (dd.plasmid_share!=null?' · '+(dd.depth!=null?'<b>'+n(dd.depth)+'</b> reads: ':'')+(dd.plasmid_share*100).toFixed(1)+'% as here, '+
          (dd.reference_share!=null?(dd.reference_share*100).toFixed(1)+'%':'-')+' as the reference':'');
      return;}
    var dep=st.dep[q]||0,b=st.seq[q];
    function pct(v){return dep?' <span class="sv-pct">('+(100*v/dep).toFixed(1)+'%)</span>':'';}
    function cell(ch){var v=st[ch.toLowerCase()][q]||0;return '<span class="sv-b" style="color:'+svCol(ch)+'"><b>'+ch+'</b> '+n(v)+pct(v)+'</span>';}
    var del=Math.max(0,dep-((st.a[q]||0)+(st.c[q]||0)+(st.g[q]||0)+(st.t[q]||0)));
    box.innerHTML='<b>Position '+n(q+1)+'</b> · called <b style="color:'+svCol(b)+'">'+esc(b)+'</b> · <b>'+n(dep)+'</b> reads &nbsp;'+
      cell('A')+cell('C')+cell('G')+cell('T')+'<span class="sv-b"><b>del</b> '+n(del)+pct(del)+'</span>'+
      ((st.md&&st.md[q])?' &nbsp;<span class="sv-md">◆ Medaka-corrected from the draft</span>':'')+
      (function(){var R=st.ref;if(!R||!refCovers(R,q))return '';var t;
        if(R.gap[q])t='not in the reference';
        else if(R.sub[q])t='the reference has <b style="color:'+svCol(R.sub[q])+'">'+esc(R.sub[q])+'</b> here';
        else t='matches the reference';
        if(R.del[q]!=null)t+='; the reference has '+esc(R.del[q]||'bases')+' after it';
        return ' &nbsp;<span class="sv-refnote">'+t+'</span>';})();
  };
  window.svInit=function(D){
    var sup=D.support; if(!sup||!sup.ready){window.__sv=null;return;}
    var prev=window.__sv, win=(prev&&prev.L===sup.length)?prev.win:[0,Math.min(sup.length,SV_DEFAULT)];
    var same=prev&&prev.L===sup.length;
    window.__sv={L:sup.length,mapL:((D.map&&D.map.length)||sup.length),
                 seq:sup.seq,a:sup.a,c:sup.c,g:sup.g,t:sup.t,dep:sup.dep,md:sup.md||null,
                 feats:(D.map&&D.map.features)||[],win:win,
                 // a live report re-renders as the run goes: keep what was found and shown
                 hl:same?prev.hl:null,hits:same?prev.hits:null,hitq:same?prev.hitq:null,hiti:same?prev.hiti:-1,
                 cur:same?prev.cur:null,
                 ref:refTrack(D)};
    var svg=document.getElementById('sv-svg'); if(!svg)return;
    var drag=false,lastX=0,downX=0,moved=false;
    svg.onwheel=function(ev){ev.preventDefault();var st=window.__sv;var r=svg.getBoundingClientRect();
      var fx=(ev.clientX-r.left)/r.width,span=st.win[1]-st.win[0];svZoomAt(ev.deltaY<0?1.3:1/1.3,st.win[0]+fx*span);};
    svg.onpointerdown=function(ev){drag=true;lastX=downX=ev.clientX;moved=false;try{svg.setPointerCapture(ev.pointerId);}catch(_){}};
    svg.onpointermove=function(ev){if(!drag)return;if(Math.abs(ev.clientX-downX)>3)moved=true;var st=window.__sv;var r=svg.getBoundingClientRect();
      var span=st.win[1]-st.win[0],dbp=-(ev.clientX-lastX)/r.width*span;lastX=ev.clientX;
      var s2=Math.max(0,Math.min(st.L-span,Math.round(st.win[0]+dbp)));st.win=[s2,s2+span];window.svDraw();};
    svg.onpointerup=function(ev){if(drag&&!moved)window.svInspect(ev.clientX);drag=false;};
    svg.onpointercancel=function(){drag=false;};
    svg.onkeydown=svKey;
    // a click on the map moves the read support to that point of the circle
    var pm=document.querySelector('.pmap');
    if(pm&&pm.getScreenCTM){pm.classList.add('pmap-go');
      pm.onclick=function(ev){var m=pm.getScreenCTM();if(!m)return;
        var pt=pm.createSVGPoint();pt.x=ev.clientX;pt.y=ev.clientY;var q=pt.matrixTransform(m.inverse());
        var dx=q.x-200,dy=q.y-200;if(dx*dx+dy*dy<70*70)return;            // the centre: the label
        var a=Math.atan2(dy,dx)+Math.PI/2;if(a<0)a+=2*Math.PI;
        var mapL=(D.map&&D.map.length)||sup.length;
        window.pvGoto(Math.floor(a/(2*Math.PI)*mapL*(sup.length/mapL)),1);};}
    window.svDraw();
    if(window.__sv.cur)window.svInspectAt(window.__sv.cur[0],window.__sv.cur[1]);   // a re-render keeps them
  };

  /* ---------- no reference: say so, and what a PASS means ---------- */
  // Without a design the verdict comes from the reads alone. The portal adds
  // window.PV_VALIDATION: a comparison made afterwards ("later"), drawn here so the report
  // doesn't go on saying nothing was compared, or a link to make one ("compare"). The strip
  // keeps its boxes either way, a muted dash where there is nothing to give.
  function nilCell(k){return '<div class="rs-cell"><div class="k">'+k+'</div><div class="v nil">-</div></div>';}
  function noRefSummary(){
    var V=window.PV_VALIDATION||{},onl=location.protocol!=='file:';
    if(V.state==='later'){
      var LV=V.validation||null;
      var vc=LV?({MATCH:'ok',DIFFERS:'info',PARTIAL:'warn',NO_MATCH:'bad'}[LV.state]||'nil'):(V.verdict==='PASS'?'ok':(V.verdict==='WARN'?'warn':'bad'));
      var vw=LV?esc(LV.label)+(LV.insert?' (insert)':'')+(LV.reason&&LV.state!=='MATCH'?'<div class="rs-how">'+esc(LV.reason)+'</div>':''):esc(V.verdict||'-');
      var nd=V.n_differences==null?'-':(V.n_differences?n(V.n_differences):'None');
      return '<div class="refsum">'+
        '<div class="rs-cell rs-main"><div class="k">Reference</div><div class="v mono">'+esc(V.name||'-')+'</div>'+
          '<div class="rs-how">compared afterwards'+(V.when?' ('+esc(V.when)+')':'')+'; the rest of this report was made without it</div></div>'+
        '<div class="rs-cell"><div class="k">Identity</div><div class="v">'+(V.identity!=null?Number(V.identity).toFixed(2)+'%':'-')+'</div></div>'+
        '<div class="rs-cell"><div class="k">Differences</div><div class="v'+(V.n_differences?(LV?' info':' bad'):(V.n_differences===0?' ok':''))+'">'+nd+'</div></div>'+
        nilCell('Size vs reference')+
        '<div class="rs-cell"><div class="k">'+(LV?'Validation':'Reference check')+'</div><div class="v '+vc+'">'+vw+'</div></div>'+
        (onl&&V.url?'<div class="rs-cell rs-act"><a class="rs-go" href="'+esc(V.url)+'">Open the validation report <span>what each difference does, base for base</span></a></div>':'')+
        '</div>';
    }
    return '<div class="refsum"><div class="rs-cell rs-main"><div class="k">Reference</div>'+
      '<div class="v">No reference given</div>'+
      '<div class="rs-how">A PASS means the reads support this sequence, not that it is your design.</div>'+
      '<div class="rs-how">To check it, add designs when you set up a run, or check it against one afterwards (Validate against a design).</div></div>'+
      nilCell('Identity')+nilCell('Differences')+nilCell('Size vs reference')+nilCell('Validation')+
      (onl&&V.state==='compare'&&V.url?'<div class="rs-cell rs-act"><a class="rs-go" href="'+esc(V.url)+'">Validate against a design <span>check it base for base against your sequence</span></a></div>':'')+
      '</div>';
  }

  /* ---------- the check against the reference (by the QC verdict) ---------- */
  // Which design the sample was checked against (the closest of several, or its own), the
  // identity, whether it differs, the design's length against the plasmid's and the
  // reference verdict; then a quiet link to the validation report, which says what each
  // difference does (the portal adds window.PV_VALIDATION when it serves the report).
  // a Validation's colour: MATCH green, DIFFERS blue (a difference can be the point),
  // PARTIAL amber, NO MATCH red, NOT COMPARED grey
  var VCLS={MATCH:'',DIFFERS:'info',PARTIAL:'warn',NO_MATCH:'fail'};
  function vClass(V){return V.state in VCLS?VCLS[V.state]:'run';}
  function refSummary(R,done){
    if(!R)return done?noRefSummary():'';
    if(R.status==='reference_not_found'||R.status==='reference_unusable'){
      return '<div class="refsum"><div class="rs-cell rs-main"><div class="k">Reference</div><div class="v">'+
        (R.status==='reference_not_found'?'No reference matched this sample':'The reference could not be used')+
        '</div><div class="rs-how">The sequence was not checked against a reference.</div></div>'+
        nilCell('Identity')+nilCell('Differences')+nilCell('Size vs reference')+nilCell('Validation')+'</div>';
    }
    var how=(R.mode==='closest'&&R.n_references>1)?('closest of '+n(R.n_references)+' references'):'the reference given for this sample';
    var ru=R.runner_up;
    if(R.mode==='closest'&&ru&&ru.more!=null&&ru.more<=20)
      how+=' · next: '+esc(ru.name)+', '+(ru.more===0?'equally close':(n(ru.more)+' difference'+(ru.more===1?'':'s')+' more'));
    // its alias names another design: a tube swap, or a mislabelled clone
    if(R.intended)how+='<div class="rs-how warn">Named for '+esc(R.intended)+'; closest is '+esc(R.name)+
      (R.intended_differences!=null?' ('+esc(R.intended)+' differs by '+n(R.intended_differences)+')':'')+'</div>';
    // 1.3.5: the identity with how much of the reference was compared
    var ident=(R.aligned&&R.identity!=null)?(R.cover?esc(R.cover.identity)+' identity / '+esc(R.cover.coverage)+' coverage<div class="rs-how">'+esc(R.cover.bp)+'</div>':R.identity.toFixed(2)+'%'):(R.status==='no_alignment'?'does not align':'-');
    var mut,mcls='';
    // the possible read errors: those the reads don't back (stored before 1.3.5: every
    // likely artifact); with the runs, neither counts towards the Validation
    var pre=R.possible_read_errors!=null?R.possible_read_errors:Math.max(0,(R.likely_artifacts||0)-(R.unresolved_runs||0));
    var runs=R.unresolved_runs||0;
    var real=R.real_differences!=null?R.real_differences:Math.max(0,(R.n_differences||0)-pre-runs);
    var noted=function(){var b=[];
      if(pre)b.push(n(pre)+' possible read error'+(pre===1?'':'s'));
      if(runs)b.push(n(runs)+' run length'+(runs===1?'':'s')+' the reads don\'t settle');
      return b.length?'<div class="rs-how">'+b.join(', ')+': noted, not counted</div>':'';};
    if(!R.aligned||R.n_differences==null){mut='-';}
    else if(!R.n_differences){mut='None';mcls=' ok';}
    else if(!real&&pre){mut='None counted'+noted();mcls=' ok';}
    else if(R.unresolved_runs&&R.unresolved_runs>=R.n_differences){
      // only long runs' lengths the reads spread over: consistent with the reference
      mut='Run length unresolved<div class="rs-how">'+n(R.unresolved_runs)+' long run'+(R.unresolved_runs===1?'':'s')+
        ' whose length the reads don\'t settle; consistent with the reference</div>';mcls=' warn';
    }
    else{
      var parts=[];if(R.snps)parts.push(n(R.snps)+' substitution'+(R.snps===1?'':'s'));
      if(R.indels)parts.push(n(R.indels)+' insertion/deletion'+(R.indels===1?'':'s'));
      mut='Yes · '+parts.join(', ');mcls=' info';
      if(pre||runs)mut+=noted().replace(': noted, not counted',' of them: noted, not counted');
    }
    var size;
    if(R.insert){size='insert of '+n(R.ref_len)+'&nbsp;bp'+(R.plasmid_covered!=null?'<div class="rs-how">covers '+Math.round(R.plasmid_covered*100)+'% of the plasmid</div>':'');}
    else if(R.plasmid_len&&R.ref_len){var dd=R.plasmid_len-R.ref_len;
      size=n(R.plasmid_len)+' / '+n(R.ref_len)+'&nbsp;bp'+(dd?'<div class="rs-how">'+(dd>0?'+':'−')+n(Math.abs(dd))+'&nbsp;bp against the reference</div>':'<div class="rs-how ok">same length as the reference</div>');}
    else size='-';
    var VV=R.validation||null;
    var vcls=VV?({MATCH:'ok',DIFFERS:'info',PARTIAL:'warn',NO_MATCH:'bad'}[VV.state]||'nil'):(R.verdict==='PASS'?'ok':(R.verdict==='WARN'?'warn':'bad'));
    var vtxt=VV?esc(VV.label)+(VV.insert?' (insert)':'')+((VV.state!=='MATCH'&&VV.reason)||(VV.notes&&VV.notes.length)?'<div class="rs-how">'+esc([VV.state!=='MATCH'?VV.reason:''].concat(VV.notes||[]).filter(Boolean).join('; '))+'</div>':''):esc(R.verdict||'-');
    var V=window.PV_VALIDATION, go='';
    if(V&&location.protocol!=='file:'){
      if(V.state==='done')go='<a class="rs-go" href="'+esc(V.url)+'">Open the validation report <span>what each difference does, base for base</span></a>';
      else if(V.state==='running')go='<a class="rs-go" href="'+esc(V.url)+'">Validation report on its way <span>what each difference does, base for base</span></a>';
      // the form's target is set once it is in the page (pvRefForm), from the portal's own path
      else if(V.make_url)go='<form class="rs-form" method="post"><button type="submit" class="rs-go">Make a validation report <span>what each difference does, base for base</span></button></form>';
    }
    return '<div class="refsum">'+
      '<div class="rs-cell rs-main"><div class="k">Reference</div><div class="v mono">'+esc(R.name||'-')+'</div><div class="rs-how">'+how+'</div></div>'+
      '<div class="rs-cell"><div class="k">Identity</div><div class="v">'+ident+'</div></div>'+
      '<div class="rs-cell"><div class="k">Differences</div><div class="v'+mcls+'">'+mut+'</div></div>'+
      '<div class="rs-cell"><div class="k">'+(R.insert?'Insert':'Size vs reference')+'</div><div class="v">'+size+'</div></div>'+
      '<div class="rs-cell"><div class="k">Validation</div><div class="v '+vcls+'">'+vtxt+'</div></div>'+
      (go?'<div class="rs-cell rs-act">'+go+'</div>':'')+'</div>';
  }

  /* ---------- the alignment to the reference ---------- */
  // An overview of the plasmid with the stretch the reference covers and a mark at each
  // difference, the counts, a plain verdict, and each difference with the reads behind it
  // (a row moves the read support to it).
  // *label*, when given, is the whole spoken description, and *span* may then be a list of
  // spans (an insert found more than once)
  function alignStrip(L,span,diffs,label){
    if(!L)return '';
    var W=900,H=46,x0=40,x1=W-16;
    function xx(p){return x0+(p/L)*(x1-x0);}
    var o='<rect x="'+x0+'" y="18" width="'+(x1-x0)+'" height="10" rx="3" fill="#E4ECEA"/>';
    function seg(a,b){o+='<rect class="al-cov" x="'+xx(a-1).toFixed(1)+'" y="18" width="'+Math.max(1,xx(b)-xx(a-1)).toFixed(1)+'" height="10" rx="3"/>';}
    var spans=(label&&span&&span.length&&typeof span[0]==='object')?span:((span&&span.length===2)?[span]:[]);
    spans.forEach(function(sp){if(sp[0]<=sp[1])seg(sp[0],sp[1]);else{seg(sp[0],L);seg(1,sp[1]);}});
    (diffs||[]).forEach(function(d){if(!d.plasmid_pos)return;var x=xx(d.plasmid_pos-0.5);
      var col=d.kind==='SNP'?'var(--fail)':'var(--warn)';
      o+='<g class="al-mark" onclick="pvGoto('+(d.plasmid_pos-1)+',1)"><title>'+esc('Base '+n(d.plasmid_pos)+': '+d.change)+'</title>'+
        '<line x1="'+x.toFixed(1)+'" y1="12" x2="'+x.toFixed(1)+'" y2="34" stroke="'+col+'" stroke-width="2"/>'+
        '<circle cx="'+x.toFixed(1)+'" cy="10" r="3.6" fill="'+col+'"/></g>';});
    o+='<text x="'+(x0-6)+'" y="27" class="axis" text-anchor="end">1</text><text x="'+x1+'" y="44" class="axis" text-anchor="end">'+n(L)+' bp</text>';
    var nd=(diffs||[]).filter(function(d){return d.plasmid_pos;}).length;
    var alab=label||('Alignment overview: '+n(L)+' bp plasmid'+(span&&span.length===2?', compared with the reference from base '+n(span[0])+' to '+n(span[1]):'')+
      ', '+(nd?nd+' difference'+(nd===1?'':'s')+' (listed in the table below)':'no differences'));
    return '<svg class="alstrip" viewBox="0 0 '+W+' '+H+'" role="img" aria-label="'+esc(alab)+'">'+o+'</svg>';
  }
  // Under each difference, a line that opens: primers either side of it (5'->3', Tm, where
  // on the plasmid, the product) and the enzymes that cut one version there and not the
  // other, with each version's fragments (validation_engine.confirm).
  function aidRow(d){
    var a=d.confirm;if(!a)return '';
    var p=a.primers,en=a.enzymes||[],sum,body='';
    if(!a.worked_out){sum=esc(a.primers_text);}
    else{
      sum=(p?esc(a.primers_text):'No primer pair')+' · '+(en.length?'Enzymes: '+en.map(function(e){return esc(e.name);}).join(', '):'No enzyme in the table');
      var pr=function(lbl,q,a1,a2){return '<div class="aidl"><span class="aidk">'+lbl+'</span><span class="aidq">5′-'+esc(q.seq)+'-3′</span> <span class="aidm">'+q.tm.toFixed(1)+' °C · '+q.length+' nt · bases '+n(a1)+' to '+n(a2)+'</span></div>';};
      body=p?(pr('Forward',p.forward,p.forward.from,p.forward.to)+pr('Reverse',p.reverse,p.reverse.to,p.reverse.from)):'<div class="aidl">'+esc(a.primers_text)+'</div>';
      body+=en.length?en.map(function(e){return '<div class="aidl"><span class="aidk">'+esc(e.name)+'</span>'+esc(e.text.slice(e.name.length+1))+' <span class="aidm">('+esc(e.site)+')</span></div>';}).join(''):'<div class="aidl">'+esc(a.enzymes_text)+'</div>';
    }
    return '<tr class="dfaid"><td colspan="5"><details><summary>'+sum+'</summary>'+body+'</details></td></tr>';
  }
  function aidNote(diffs){
    var withAid=diffs.filter(function(d){return d.confirm;}).length;
    if(!withAid)return '';
    return '<p class="aidnote">Primers and enzymes are worked out on this plasmid; the design\'s version is this plasmid with the design\'s bases at that difference.'+
      (withAid<diffs.length?' Worked out for '+n(withAid)+' of the '+n(diffs.length)+' differences.':'')+'</p>';
  }
  function alignSection(D){
    var vf=D.verification||{},R=D.reference||{};
    var diffs=vf.differences||[];var nvar=(vf.snp||0)+(vf.ins||0)+(vf.del||0);var covOk=vf.coverage_ok!==false;
    var region=!!vf.region;var ok=(nvar===0&&covOk&&!region);
    var share=function(v){return v==null?'-':(v*100).toFixed(1)+'%';};
    // how much of the plasmid the reference covers, in words (reference_validation.coverage_text):
    // a whole percentage would say "100%" for a reference a few bases short
    var covTxt='';
    if(region){var cv=Math.max(0,Math.min(1,vf.plasmid_covered||0)),PL=vf.plasmid_len||(D.map&&D.map.length)||0,
        left=Math.round((1-cv)*PL),rest=left<100?n(left)+' bp':'about '+n(Math.round(left/10)*10)+' bp';
      covTxt=(!PL||left<=0)?(cv>=0.995?'the whole plasmid':Math.round(cv*100)+'% of the plasmid'):
        (cv<0.99?Math.round(cv*100)+'% of the plasmid':((cv*100).toFixed(1)!=='100.0'?(cv*100).toFixed(1)+'% of the plasmid':'all but '+rest+' of the plasmid'));
      covTxt+=' ('+n(vf.ref_len)+' bp)'+((PL&&left>0)?'; the rest of the plasmid was not checked':', checked as an insert');}
    var head=ok?'Identical to the reference':(!covOk?'Does not cover the full reference':(nvar?nvar+' difference'+(nvar===1?'':'s')+' from the reference':'Matches the part the reference covers'));
    var sub=ok?'Identical to the reference across its full length.':(!covOk?'The aligned region matches, but the plasmid does not span the whole reference.':(nvar?(nvar===1?'It is':'Each is')+' listed below with the reads behind it.':'The reference covers '+covTxt+'.'));
    if(nvar&&region)sub+=' The reference covers '+covTxt+'.';
    if(vf.extra_plasmid){var pc=Math.round((vf.plasmid_covered||0)*100);head='The reference covers only '+pc+'% of the plasmid';
      sub='The rest of the plasmid is not in it. If the reference is part of the design, mark it as an insert (or supply the insert alone) or give the full design; if it is the full design, the plasmid carries extra sequence.'+(nvar?' The differences inside it are listed below.':'');}
    // in the Validation's colours (1.3.5): a difference is blue, not a failure
    var VA=(D.reference&&D.reference.validation)||null;
    if(VA&&VA.state==='MATCH'&&nvar&&!region){head='Matches the reference';
      sub='The '+(nvar===1?'change':nvar+' changes')+' listed below '+(nvar===1?'sits':'sit')+' where nanopore reads often go wrong, and the reads don\'t back '+(nvar===1?'it':'them')+', so '+(nvar===1?'it is':'they are')+' noted, not counted.';}
    var tone=VA?({MATCH:'var(--pass-ink)',DIFFERS:'#3D5A80',PARTIAL:'var(--warn-ink)',NO_MATCH:'#C0392B'}[VA.state]||'var(--muted)'):
      (ok?'var(--pass-ink)':((!covOk||vf.extra_plasmid)?'var(--warn-ink)':(nvar?'#3D5A80':'var(--warn-ink)')));
    var L=(D.map&&D.map.length)||(D.support&&D.support.length)||(D.glance&&D.glance.length)||0;
    var tbl=diffs.length?('<div style="overflow-x:auto;margin-top:18px"><table class="ftbl dftbl"><thead><tr><th style="text-align:right">Base</th><th>Change</th><th style="text-align:right">Reads</th><th>Where</th><th>What the reads suggest</th></tr></thead><tbody>'+
      diffs.map(function(d){
        var reads=d.plasmid_share!=null?(share(d.plasmid_share)+' as here<br>'+share(d.reference_share)+' as the reference'):'-';
        var where=d.feature?esc(d.feature)+(d.frame?' ('+esc(d.frame)+')':''):'-';
        var go=d.plasmid_pos?' class="dfrow" tabindex="0" title="Show the reads at base '+n(d.plasmid_pos)+'" onclick="pvGoto('+(d.plasmid_pos-1)+',1)" onkeydown="if(event.key===\'Enter\'||event.key===\' \'){event.preventDefault();pvGoto('+(d.plasmid_pos-1)+',1);}"':'';
        return '<tr'+go+'><td style="text-align:right">'+n(d.plasmid_pos)+'</td><td>'+esc(d.change)+'</td><td style="text-align:right">'+reads+'</td><td>'+where+'</td><td>'+esc(d.reading||'')+'</td></tr>'+aidRow(d);
      }).join('')+'</tbody></table></div>'+aidNote(diffs)):'';
    return alignStrip(L,R.plasmid_span,diffs)+
      '<div class="alleg"><span><i class="al-cov-i"></i>compared with the reference</span><span><i style="background:var(--fail)"></i>substitution</span><span><i style="background:var(--warn)"></i>insertion or deletion</span></div>'+
      '<div class="grid2"><div class="rows">'+
      row('Identity to the reference',(vf.identity!=null?vf.identity.toFixed(2):'-')+'%  '+(ok&&(vf.identity||0)>=99?'<span class="pill g">≥ 99%</span>':''))+
      (region?row('Reference covers',covTxt):(R.ref_len?row('Reference length',n(R.ref_len)+' bp'+(R.plasmid_len&&R.plasmid_len!==R.ref_len?' (plasmid '+n(R.plasmid_len)+' bp)':'')):''))+
      row('Substitutions',n(vf.snp))+row('Insertions',n(vf.ins))+row('Deletions',n(vf.del))+
      '</div><div style="align-self:center"><div class="verify '+(ok?'pass':'')+'"><div><div style="font-weight:640;font-size:14px;margin-bottom:5px;color:'+tone+'">'+head+'</div><p style="margin:0;font-size:12.5px;color:var(--muted);line-height:1.55">'+sub+'</p></div></div></div></div>'+tbl;
  }

  /* ---------- the second version (1.3.4) ---------- */
  // A sample holding two versions of its plasmid: the other one, built from the reads that
  // carry it. Each version's share of the reads that match one better, its download (the file
  // beside the report in an export, the portal's link otherwise), and where the two differ, in
  // the design-differences table's form. One not delivered says why.
  function versionPanel(D){
    var V=D.second_version;if(!V)return '';
    var sites=(V.sites||[]).join('; ');
    if(!V.built)return '<div class="verbanner"><b>Second version not delivered.</b> '+
      (sites?'The reads at '+esc(sites)+' were checked: ':'')+esc(V.note||V.status||'not built')+'.</div>';
    var f=((D.deliverables&&D.deliverables.files)||[]).filter(function(x){return x.key==='second_version';})[0];
    var href=f?(window.PV_BUNDLE?encodeURIComponent(f.name):f.url):null;
    var name=V.file||(f&&f.name)||'';
    var link=href?' <a href="'+esc(href)+'">'+esc(name)+'</a>':(name?' It is '+esc(name)+' in the run\'s export.':'');
    var pct=function(x){return x==null?'-':Math.round(x*100)+'%';};
    var told=(V.reads_second||0)+(V.reads_delivered||0);
    var rows=(V.differences||[]).map(function(d){
      var where=d.feature?esc(d.feature)+(d.frame?' ('+esc(d.frame)+')':''):'-';
      var go=d.pos?' class="dfrow" tabindex="0" title="Show the reads at base '+n(d.pos)+'" onclick="pvGoto('+(d.pos-1)+','+(d.length||1)+')" onkeydown="if(event.key===\'Enter\'||event.key===\' \'){event.preventDefault();pvGoto('+(d.pos-1)+','+(d.length||1)+');}"':'';
      return '<tr'+go+'><td style="text-align:right">'+n(d.pos)+'</td><td>'+esc(d.change)+'</td><td>'+where+'</td></tr>';
    }).join('');
    return '<div class="verbanner"><b>Second version of the plasmid.</b> The reads hold two versions'+
      (sites?' (flagged at '+esc(sites)+')':'')+'. The second was built from the reads that carry it'+
      (V.length?' ('+n(V.length)+' bp)':'')+'.'+link+
      '<div class="vershare"><span><b>'+pct(V.share==null?null:1-V.share)+'</b> of the reads match the delivered sequence ('+n(V.reads_delivered||0)+')</span>'+
      '<span><b>'+pct(V.share)+'</b> match the second version ('+n(V.reads_second||0)+')</span>'+
      '<span class="verof">of the '+n(told)+' reads that match one version better</span></div>'+
      (rows?'<div style="overflow-x:auto"><table class="ftbl dftbl vertbl"><thead><tr><th style="text-align:right">Base</th><th>Change</th><th>Where</th></tr></thead><tbody>'+rows+'</tbody></table></div>':'')+
      '</div>';
  }

  /* ---------- long homopolymers, read by read ---------- */
  // Each run of 8 or more: its length here, the lengths most reads show, the reference's
  // length, and whether the reads back the sequence's length. Nanopore reads miscount long
  // runs, so this is where two clones of one plasmid can differ by a base or two.
  function hpTable(D){
    var H=D.homopolymer_runs||[];if(!H.length)return '';
    var withRef=H.some(function(h){return h.reference!=null;});
    var rows=H.map(function(h,hi){
      // most reads showing another length than the sequence's is the hac miscount to look at
      var off=h.mode!=null&&h.mode!==h.length;
      var reads=h.mode==null?'-':((off?'<b class="hp-no">':'')+h.mode+' '+esc(h.base)+(off?'</b>':'')+' in '+Math.round((h.mode_share||0)*100)+'%'+
        (h.lo!=null&&h.hi!=null&&h.lo!==h.hi?' <span class="hp-rng">('+h.lo+'–'+h.hi+')</span>':''));
      var back=h.backed==null?'<span class="hp-few">too few reads</span>':(h.backed?'<span class="hp-ok">yes</span>':'<span class="hp-no">uncertain</span>');
      var ref=withRef?('<td style="text-align:right">'+(h.reference==null?'-':(h.reference+' '+esc(h.base)+(h.reference!==h.length?' <span class="hp-no">differs</span>':'')))+'</td>'):'';
      var go='pvGoto('+(h.start-1)+','+h.length+')';
      return '<tr onclick="'+go+'" title="Show its reads"><td style="text-align:right"><button type="button" class="golink" id="hpgo-'+hi+'" onclick="event.stopPropagation();'+go+'">'+n(h.start)+'</button>'+
        (h.across_origin?' <span class="hp-few">across base 1</span>':'')+'</td>'+
        '<td style="text-align:right"><b>'+h.length+' '+esc(h.base)+'</b></td><td style="text-align:right">'+reads+'</td>'+ref+'<td>'+back+'</td></tr>';
    }).join('');
    return '<div class="hpbox"><div class="subh">Long homopolymers <span>8 or more of one base, measured read by read; nanopore reads often miscount runs this long, so clones of one plasmid can differ by a base or two here</span></div>'+
      '<div style="overflow-x:auto"><table class="ftbl hptbl"><thead><tr><th style="text-align:right">Base</th><th style="text-align:right">This sequence</th><th style="text-align:right">Most reads show (range)</th>'+
      (withRef?'<th style="text-align:right">Reference</th>':'')+'<th>Reads back it</th></tr></thead><tbody>'+rows+'</tbody></table></div></div>';
  }

  /* ---------- the insert between the primers (--primers) ---------- */
  // Each primer pair: where its insert sits on the plasmid (a strip, split across base 1),
  // its length, strand and mismatches, and the insert reference when the design has one.
  // A label only; the verdict doesn't use it.
  /* ---------- linearisation at a cut site (1.3.4 #43, information only) ---------- */
  // The read ends around the plasmid, one bar per bin, the cut site marked: a cut molecule's
  // reads end there, an uncut one's anywhere. Each bar's tooltip gives its bases and count.
  function linPlot(L,len){
    var B=L.bins||[],bp=L.end_bin_bp||1; if(!B.length)return '';
    len=len||B.length*bp;
    var W=520,HT=150,padL=40,padR=8,padB=22,padT=16,maxC=0;
    B.forEach(function(c){if(c>maxC)maxC=c;});
    var yMax=niceCeil(maxC||1),s='';
    function xx(v){return padL+(v/len)*(W-padL-padR);}
    function yy(c){return padT+(1-c/yMax)*(HT-padT-padB);}
    var bw=Math.max((W-padL-padR)*bp/len-1,0.8);
    for(var i=0;i<=3;i++){var val=yMax*i/3,gy=yy(val);
      s+='<line x1="'+padL+'" y1="'+gy.toFixed(1)+'" x2="'+(W-padR)+'" y2="'+gy.toFixed(1)+'" stroke="#EDF3F1" stroke-width="1"/>'+
        '<text x="'+(padL-5)+'" y="'+(gy+3).toFixed(1)+'" class="axis" text-anchor="end">'+kLab(val)+'</text>';}
    var s0=parseInt(((L.positions||'').split(':')[0]||'').split('-')[0],10)||0;
    B.forEach(function(c,i){if(c<=0)return;var y=yy(c),a=i*bp,b=Math.min(len,(i+1)*bp),
      at=s0&&s0-1>=a&&s0-1<b;
      s+='<rect x="'+xx(a).toFixed(1)+'" y="'+y.toFixed(1)+'" width="'+bw.toFixed(1)+'" height="'+(HT-padB-y).toFixed(1)+
        '" rx="1" fill="'+(at?'#0B6E64':'#5B9F95')+'"><title>'+esc('Bases '+n(a+1)+'-'+n(b)+': '+n(c)+' read ends')+'</title></rect>';});
    if(s0){var mx=xx(s0-1),right=mx>W-70;
      s+='<line x1="'+mx.toFixed(1)+'" y1="'+(padT-6)+'" x2="'+mx.toFixed(1)+'" y2="'+(HT-padB)+'" stroke="#A16B1B" stroke-width="1.6" stroke-dasharray="4 3"/>'+
        '<text x="'+(mx+(right?-5:5)).toFixed(1)+'" y="'+(padT-2)+'" class="axis" text-anchor="'+(right?'end':'start')+'">cut site</text>';}
    var step=len<=2500?500:len<=9000?1000:len<=22000?2000:5000;
    for(var v=step;v<len;v+=step)s+='<text x="'+xx(v).toFixed(1)+'" y="'+(HT-6)+'" class="axis" text-anchor="middle">'+(v/1000)+'k</text>';
    s+='<line x1="'+padL+'" y1="'+(HT-padB)+'" x2="'+(W-padR)+'" y2="'+(HT-padB)+'" stroke="#C7D6D2" stroke-width="1"/>';
    var cap='Read ends around the plasmid';
    return '<div class="chart"><div class="cap"><span>'+cap+'</span><span>bin '+n(bp)+'&nbsp;bp</span></div>'+
      '<svg viewBox="0 0 '+W+' '+HT+'" role="img" aria-label="'+esc(cap+', in '+bp+' bp bins'+(s0?', the cut site at base '+n(s0):''))+'">'+s+'</svg></div>';
  }
  // [hint, body] for the Linearisation section, or null without a cut site. The share is
  // shown with the sum it comes from: (ends / 2) / (ends / 2 + reads through the site).
  function linSection(D){
    var L=D.linearisation; if(!L)return null;
    var site=(L.enzyme?L.enzyme+', ':'')+L.site;
    var hint='cut site '+site+(L.where?', '+L.where:'')+' · information only, it changes no verdict';
    var how='<div class="linfoot">'+(L.reads_used!=null?'Counted on the '+n(L.reads_used)+' reads the read support uses, those aligned to the delivered sequence, so host DNA and short fragments are left out. ':'')+
      'A read ends at the site when an end of its alignment is within '+esc(L.tolerance_bp)+' bases of it, and runs through the site with '+esc(L.margin_bp)+
      ' bases aligned either side. A cut molecule gives two read ends at the site, whichever kit was used; an uncut molecule gives one read through it. '+
      'Tested on reads cut in silico, not yet on laboratory mixes of cut and uncut plasmid.</div>';
    if(L.linearised==null)return [hint,'<div class="linnote">'+esc(L.note||L.percent)+'</div>'+how];
    var share=L.percent.split(' (')[0],ci=(L.percent.split(' (')[1]||'').replace(')','');
    var cut=L.cut_molecules,unc=L.uncut_molecules,len=(D.map&&D.map.length)||(D.support&&D.support.length)||0;
    var both=L.reads_ending_at_site!==L.read_ends_at_site;
    var body='<div class="grid2">'+linPlot(L,len)+'<div>'+
      '<div class="linhead"><span class="big num">'+esc(share)+'</span> linearised <span class="linci">('+esc(ci)+')</span></div>'+
      '<div class="linsum num">'+n(cut)+' cut molecules ÷ ('+n(cut)+' cut + '+n(unc)+' uncut)</div>'+
      '<div class="rows">'+
        row('Read ends at the site',n(L.read_ends_at_site)+'<span class="why">two per cut molecule'+(both?', in '+n(L.reads_ending_at_site)+' reads':'')+'</span>')+
        row('Reads running through it',n(L.reads_through)+'<span class="why">one per uncut molecule</span>')+
        row('Reads ending elsewhere',n(L.reads_elsewhere)+'<span class="why">not counted</span>')+
      '</div></div></div>'+how;
    return [hint,body];
  }

  function insertSection(D){
    var I=D.inserts;if(!I||!I.sets||!I.sets.length)return '';
    var L=(D.map&&D.map.length)||(D.support&&D.support.length)||(D.glance&&D.glance.length)||0;
    var mm=I.max_mismatches,mmTxt='up to '+n(mm)+' mismatch'+(mm===1?'':'es')+' in each';
    function where(c){
      var go='pvGoto('+(c.start-1)+','+c.length+')';
      return '<button type="button" class="golink" onclick="'+go+'" title="Show its reads">bases '+n(c.start)+' to '+n(c.end)+'</button>'+
        (L?' of '+n(L):'')+(c.crosses_origin?', across base 1':'');}
    function mis(c){var p=[];if(c.mm5)p.push(n(c.mm5)+' in the 5′ primer');if(c.mm3)p.push(n(c.mm3)+' in the 3′ primer');
      return p.length?p.join(', '):'none';}
    return I.sets.map(function(s){
      var C=s.candidates||[],nm=esc(s.name),out='',say='';
      if(s.status==='not_found')say='Neither primer of '+nm+' was found on either strand, with '+esc(mmTxt.replace(' in each',''))+'.';
      else if(s.status==='only_5_primer')say='Only the 5′ primer was found'+(s.site?' (bases '+n(s.site.start)+' to '+n(s.site.end)+')':'')+'.';
      else if(s.status==='only_3_primer')say='Only the 3′ primer was found'+(s.site?' (bases '+n(s.site.start)+' to '+n(s.site.end)+')':'')+'.';
      else if(s.status==='primers_not_facing')say='Both primers were found, but not facing each other, so they bound no insert.';
      else if(s.status==='no_sequence')say='There is no sequence to look in.';
      else if(C.length>1)say='The '+nm+' primers bind at more than one place: '+n(C.length)+' inserts, '+(C.length===2?'both':'all')+' listed.';
      if(C.length){
        var spans=C.map(function(c){return [c.start,c.end];});
        out+=alignStrip(L,spans,[],'Insert overview: '+n(L)+' bp plasmid, '+C.map(function(c){
          return 'the insert from base '+n(c.start)+' to '+n(c.end);}).join(', ')+' ('+s.name+' primers)');
        out+='<div class="alleg"><span><i class="al-cov-i"></i>the insert, primers included</span></div>';
      }
      var rows=row('Primers',nm+' ('+mmTxt+')');
      C.forEach(function(c,k){
        var pre=C.length>1?'Insert '+(k+1)+': ':'';
        rows+=row(pre+'Where',where(c))+row(pre+'Length',n(c.length)+' bp, primers included')+
          row(pre+'Strand',c.strand==='-'?'on the other strand (written 5′ primer first)':'as delivered')+
          row(pre+'Mismatches',mis(c));});
      var R=s.reference;
      if(R&&C.length===1){var c0=C[0],same=R.span&&R.span[0]===c0.start&&R.span[1]===c0.end;
        rows+=row('Insert reference',esc(R.name)+' · '+(R.span?(same?'covers the same bases':'covers bases '+n(R.span[0])+' to '+n(R.span[1])):'does not align here')+
          (R.differences!=null&&R.span?', '+(R.differences?n(R.differences)+' difference'+(R.differences===1?'':'s'):'no differences'):''));}
      return '<div class="insbox">'+out+(say?'<p class="inssay">'+say+'</p>':'')+'<div class="rows">'+rows+'</div></div>';
    }).join('');
  }

  /* ---------- Details: folds that say more about the sequence ---------- */
  // Each fold is a function of the report data returning its <details> HTML, or '' when it
  // has nothing to show. Later extras join DETAIL_FOLDS; the section shows when any has.
  function dotSVG(P){
    var L=P.length,S=320,m=26,w=S-m-6,sc=w/L,o='';
    function xy(v){return (m+v*sc).toFixed(1);}
    o+='<rect x="'+m+'" y="'+m+'" width="'+w+'" height="'+w+'" fill="#fff" stroke="#C7D6D2"/>';
    (P.arrays||[]).forEach(function(a){var x=xy(a.start-1),wd=Math.max(1,(a.end-a.start+1)*sc).toFixed(1);
      o+='<rect class="dp-band" x="'+x+'" y="'+m+'" width="'+wd+'" height="'+w+'"/>'+
         '<rect class="dp-band" x="'+m+'" y="'+x+'" width="'+w+'" height="'+wd+'"/>';});
    o+='<line x1="'+m+'" y1="'+m+'" x2="'+(m+w)+'" y2="'+(m+w)+'" stroke="#C7D6D2" stroke-width="1.2" vector-effect="non-scaling-stroke"/>';
    (P.segments||[]).slice(0,400).forEach(function(g){var a=g[0]-1,b=g[1],k=g[2],inv=g[3];
      var line=function(x1,y1,x2,y2){o+='<line class="'+(inv?'dp-inv':'dp-dir')+'" x1="'+xy(x1)+'" y1="'+xy(y1)+'" x2="'+xy(x2)+'" y2="'+xy(y2)+'"/>';};
      if(inv){line(a,b,a+k,b-k);line(b,a,b-k,a+k);}
      else{line(a,b-1,a+k,b-1+k);line(b-1,a,b-1+k,a+k);}});
    [[0,'1'],[L,kLab(L)]].forEach(function(t){var p=xy(t[0]);
      o+='<text class="axis" x="'+p+'" y="'+(m-8)+'" text-anchor="'+(t[0]?'end':'start')+'">'+t[1]+'</text>';
      if(t[0])o+='<text class="axis" x="'+(m-4)+'" y="'+p+'" text-anchor="end">'+t[1]+'</text>';});
    var na=(P.arrays||[]).length;
    var lab='Dot plot of the '+n(L)+' bp sequence against itself: '+n(P.n_direct||0)+' direct repeat'+(P.n_direct===1?'':'s')+', '+
      n(P.n_inverted||0)+' inverted repeat'+(P.n_inverted===1?'':'s')+(na?', '+n(na)+' repeat array'+(na===1?'':'s'):'')+' (the longest are listed below)';
    return '<svg class="dotsvg" viewBox="0 0 '+S+' '+S+'" role="img" aria-label="'+esc(lab)+'">'+o+'</svg>';
  }
  function dotFold(D){
    var P=D.dotplot;if(!P)return '';
    var body;
    if(!P.ready)body='<p class="dp-cap">'+(P.why==='repetitive'?'The sequence is too repetitive to draw: it holds too many matching stretches.':'The sequence is too short to draw.')+'</p>';
    else{
      var lst=(P.longest||[]).map(function(r){
        var go='pvGoto('+(r.first[0]-1)+','+r.n+')';
        var x1=r.first[0]>r.first[1]||r.second[0]>r.second[1];
        return '<li><button type="button" class="golink" onclick="'+go+'" title="Show its reads">'+(r.inv?'Inverted repeat':'Direct repeat')+', '+n(r.n)+' bp</button>: bases '+
          n(r.first[0])+' to '+n(r.first[1])+' and '+n(r.second[0])+' to '+n(r.second[1])+(r.inv?' (on the other strand)':'')+(x1?' (across base 1)':'')+'</li>';}).join('');
      body='<div class="dpwrap">'+dotSVG(P)+'<div class="dplist">'+
        (lst?'<div class="subh">The longest repeats</div><ol>'+lst+'</ol>'+(P.n_total>(P.longest||[]).length?'<p class="dp-more">'+n(P.n_total)+' in all.</p>':''):
          '<p>No stretch of 30 bases or more is found twice in this sequence.</p>')+
        '<div class="dp-key"><span><i class="dp-k-dir"></i>direct repeat</span><span><i class="dp-k-inv"></i>inverted repeat</span>'+
        ((P.arrays||[]).length?'<span><i class="dp-k-band"></i>repeat array</span>':'')+'</div></div></div>'+
        '<p class="dp-cap">Each line is a stretch of at least 30 bases found twice in this sequence, read on both strands of the circle: along the diagonal for a direct repeat, across it for an inverted repeat. The main diagonal is the sequence matching itself. Matches are exact runs of '+n(P.k||16)+' bases, joined across a single differing base. It changes no verdict.</p>';
    }
    return '<details class="fold" id="dotplot"'+(P.open?' open':'')+'><summary>Dot plot: the sequence against itself'+
      (P.open&&P.open_why?'<span class="fold-why">open: '+esc(P.open_why)+'</span>':'')+'</summary>'+body+'</details>';
  }
  var DETAIL_FOLDS=[dotFold];
  function detailsSection(D){return DETAIL_FOLDS.map(function(f){try{return f(D)||'';}catch(_){return '';}}).join('');}

  /* ---------- search, and moving the read support from the map and the tables ---------- */
  function revcomp(q){var c={A:'T',C:'G',G:'C',T:'A',N:'N'};return q.split('').reverse().map(function(b){return c[b]||'N';}).join('');}
  // Move the read support to bases p..p+len-1 (0-based), highlight them, and bring the
  // viewer into sight. The current zoom is kept when it shows the bases.
  window.pvGoto=function(p,len){
    var st=window.__sv; if(!st)return;
    len=Math.max(1,len||1); p=((Math.round(p)%st.L)+st.L)%st.L;
    var span=st.win[1]-st.win[0];
    if(span>SV_DETAIL)span=SV_DEFAULT;
    if(len+10>span)span=Math.min(st.L,len+20);
    var c=p+len/2,s=Math.round(c-span/2); s=Math.max(0,Math.min(st.L-span,s));
    st.win=[s,s+span]; st.hl=[p,Math.min(st.L,p+len)]; window.svDraw();
    var box=document.getElementById('sv-svg');
    if(box&&box.getBoundingClientRect){var r=box.getBoundingClientRect();
      if(r.top<0||r.bottom>(window.innerHeight||800))box.scrollIntoView({behavior:svCalm()?'auto':'smooth',block:'center'});}
  };
  // A position (1-based; commas allowed) or a sequence of any length, as it is shown: the
  // plasmid's sequence on the strand drawn (no reverse complement, which would find GGGG for
  // CCCC), and the reference's line where it has its own base. A match may run across base 1.
  // Enter again (or the arrows) steps through the matches.
  window.pvFind=function(q,step){
    var st=window.__sv,info=document.getElementById('sv-qinfo'); if(!st)return;
    q=String(q||'').trim();
    function say(t){if(info)info.textContent=t;
      var many=!!(st.hits&&st.hits.length>1);
      ['sv-prev','sv-next'].forEach(function(id){var b=document.getElementById(id);if(b)b.disabled=!many;});}
    if(!q){st.hits=null;st.hitq=null;st.hl=null;say('');window.svDraw();return;}
    var num=q.replace(/[,\s]/g,'');
    if(/^\d+$/.test(num)){var p=parseInt(num,10);
      if(p<1||p>st.L){say('positions run 1 to '+n(st.L));return;}
      st.hits=null;st.hitq=null;window.pvGoto(p-1,1);st.cur=[p-1,null];window.svDraw();window.svInspectAt(p-1);
      say('base '+n(p));return;}
    var seq=q.toUpperCase().replace(/\s/g,'');
    if(!/^[ACGTN]+$/.test(seq)){st.hits=null;st.hitq=null;say('a position, or bases (A, C, G, T)');return;}
    if(!st.hits||st.hitq!==seq){
      var hay=st.seq.join?st.seq.join(''):String(st.seq),hits=[],seen={};
      function scan(text,where){
        var dbl=text+text.slice(0,seq.length-1),re=new RegExp(seq.replace(/N/g,'.'),'g'),m;
        while((m=re.exec(dbl))!==null){
          if(m.index<st.L&&!seen[m.index]){seen[m.index]=1;hits.push([m.index,where]);}
          re.lastIndex=m.index+1;}}
      scan(hay,'');
      // the reference's line, as drawn: its own base at a substitution, '-' where the plasmid
      // has bases it lacks; only where it differs does it add a match the sequence doesn't have
      var RT=st.ref;
      if(RT&&(Object.keys(RT.sub).length||Object.keys(RT.gap).length)){
        var rl=hay.split('');
        for(var i=0;i<rl.length;i++){if(!refCovers(RT,i))rl[i]='.';else if(RT.gap[i])rl[i]='-';else if(RT.sub[i])rl[i]=RT.sub[i];}
        scan(rl.join(''),' (reference)');
      }
      hits.sort(function(a,b){return a[0]-b[0];});
      st.hits=hits;st.hitq=seq;st.hiti=-1;
    }
    if(!st.hits.length){say('not found');st.hl=null;window.svDraw();return;}
    st.hiti=((st.hiti+(step==null?1:step))%st.hits.length+st.hits.length)%st.hits.length;
    var h=st.hits[st.hiti];window.pvGoto(h[0],seq.length);
    say((st.hiti+1)+' of '+st.hits.length+' · base '+n(h[0]+1)+h[1]);
  };
  // As the box is typed in: search a moment after the typing stops and go to the first match
  // (the only one, when there is one); the same text again is left where it is.
  var svFindTimer=null;
  window.pvFindLive=function(q){
    clearTimeout(svFindTimer);
    svFindTimer=setTimeout(function(){
      var st=window.__sv; if(!st)return;
      var k=String(q||'').trim().toUpperCase().replace(/\s/g,'');
      if(k&&st.hits&&st.hitq===k)return;
      window.pvFind(q);},200);
  };
  // Ctrl+F (Cmd+F) after a click on the plasmid map or the read support goes to the search
  // box; anywhere else it stays the browser's own find.
  if(!window.__svFindKeys){window.__svFindKeys=true;var svLastIn=false;
    document.addEventListener('mousedown',function(e){
      svLastIn=!!(e.target&&e.target.closest&&e.target.closest('.mapbox,.svbox'));},true);
    document.addEventListener('keydown',function(e){
      if(!svLastIn||!(e.ctrlKey||e.metaKey)||e.altKey||String(e.key).toLowerCase()!=='f')return;
      var box=document.getElementById('sv-q'); if(!box)return;
      e.preventDefault();box.focus();box.select();});}
  // printed, each difference's primers and enzymes show open
  if(!window.__pvAidPrint){window.__pvAidPrint=true;
    window.addEventListener('beforeprint',function(){
      [].forEach.call(document.querySelectorAll('.dfaid details, details.fold'),function(x){x.open=true;});});}

  /* ---------- main render ---------- */
  window.render=function(D){
    // a live report polls every 1.5 s: the same data again leaves the page (and the focus,
    // the selection and a screen reader's place) as it is
    var sheet=document.getElementById('sheet'),key=null;
    try{key=JSON.stringify([D,window.PV_VALIDATION||null,window.PV_CROSSCHECK||null]);}catch(_){}
    if(key!==null&&key===window.__pvKey&&sheet.firstChild)return;
    window.__pvKey=key;
    var s=D.sample||{}, html='';
    var errored=!!D.error, terminal=errored||!!D._done;
    // A step's section shows a spinner while the run is still going; but once the run has
    // stopped - errored partway, or finished without ever producing this step's output -
    // say so plainly instead of spinning on data that will never arrive.
    function waiting(spinLabel,stepName){
      if(!terminal)return spin(spinLabel);
      return '<div class="stepfail">'+icHide(CROSS)+'<div><div class="t">'+esc(stepName||'This step')+' did not complete</div>'+
        '<div class="d">'+(errored?'The run stopped before this step produced results - see the error above.'
          :'The run finished without producing this step’s output - see the QC checklist for why.')+'</div></div></div>';
    }
    // header
    var v=D.verdict||{}, chip;
    // 1.3.5: how the plasmid compares with its design, read on its own beside the QC verdict
    var V0=(D.reference&&D.reference.validation)||null;
    // a blank well is judged once the whole run has finished, after this report was baked:
    // the portal's run-level labels carry its verdict
    var xcv=window.PV_CROSSCHECK;
    if(v.control&&xcv&&xcv.control_verdict){
      v.status=xcv.control_verdict; v.note=xcv.control_text;
      v.reasons=xcv.control_verdict==='PASS'?[]:[xcv.control_text];
    }
    // A multi-size fan-out still running takes precedence over the baseline size's outcome:
    // a failed dominant size must not read as "failed" while the other sizes are still going.
    var msRun=!!D.multisize_running && !D._done;
    if(msRun){ chip='<span class="chip run"><span class="sp"></span>Processing</span>'; }
    else if(D.error){
      chip='<span class="chip fail"><svg class="glyph" aria-hidden="true" focusable="false" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round"><circle cx="12" cy="12" r="10"/><path d="M15 9l-6 6M9 9l6 6"/></svg>Error</span>';}
    else if(v.ready){var cls=v.status==='PASS'?'':(v.status==='WARN'?'warn':'fail');
      var gl=v.status==='PASS'?'<path d="M20 6 9 17l-5-5"/>':(v.status==='WARN'?'<path d="M12 9v4M12 17h.01"/><path d="M10.3 3.9 1.8 18a2 2 0 0 0 1.7 3h17a2 2 0 0 0 1.7-3L13.7 3.9a2 2 0 0 0-3.4 0z"/>':'<circle cx="12" cy="12" r="10"/><path d="M15 9l-6 6M9 9l6 6"/>');
      chip='<span class="chip '+cls+'"><svg class="glyph" aria-hidden="true" focusable="false" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round">'+gl+'</svg>'+v.status+'</span>';}
    else chip='<span class="chip run"><span class="sp"></span>Processing</span>';
    var errBanner=(D.error&&!msRun)?('<div class="errbanner"><b>Pipeline error - the run stopped before finishing.</b> The sections below show how far it got.<pre>'+esc(D.error)+'</pre></div>'):'';
    // a check the preset did not run is not one of the checks counted, and is said so
    var nskip=(D.checks&&D.checks.items)?D.checks.items.filter(function(i){return i[2]==='skip';}).length:0;
    var nchk=(D.checks&&D.checks.items)?D.checks.items.length-nskip:0;
    var pre=D.preset||null;
    var passchk=(D.checks&&D.checks.items)?D.checks.items.filter(function(i){return i[2]===true||i[2]==='pass';}).length:0;
    html+='<header class="head"><div class="head-top"><div class="brand"><span class="dot"></span> PlasValidate <small>· Nanopore clone validation</small></div>'+
      (v.ready?'<button type="button" class="printbtn" onclick="window.print()" title="Print, or save as a PDF">Print / PDF</button>':'')+
      '<span class="tag">'+esc(s.barcode||'')+'</span></div>'+
      '<div class="head-main"><div class="title"><div class="eyebrow">Plasmid validation report'+(pre?' · '+esc(pre.label)+' preset':'')+'</div><h1>'+esc(s.alias||s.barcode||'-')+'</h1>'+
      '<p>'+(v.control?'A blank well: its reads are matched against the run\u2019s plasmids, not assembled.':D.assembly&&D.assembly.ready?('Recovered a <b>'+n(D.assembly.length)+'&nbsp;bp '+(D.assembly.circular?'circular':'linear')+' plasmid</b>'+(D.map&&D.map.features&&D.map.features.length?' carrying '+D.map.features.length+' annotated features.':'.')):'Processing sequencing reads - results will populate below as each step completes.')+'</p></div>'+
      '<div class="verdicts"><div class="verdict">'+(V0&&v.ready&&!msRun?'<span class="vk">QC</span>':'')+chip+'<span class="sub">'+(msRun?'validating multiple sizes':(D.error?'failed':(v.ready?(passchk+' / '+nchk+' QC checks'+(nskip?' · '+nskip+' not run ('+esc(pre?pre.label:'preset')+')':'')):'in progress')))+'</span></div>'+
      (V0&&v.ready&&!msRun?'<div class="verdict"><span class="vk">Validation</span><span class="chip '+vClass(V0)+'">'+'<svg class="glyph" aria-hidden="true" focusable="false" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round">'+({MATCH:'<circle cx="12" cy="12" r="10"/><path d="M8 12.5l3 3 5-6"/>',DIFFERS:'<circle cx="12" cy="12" r="10"/><path d="M7.5 10h9M7.5 14h9M14 7l-4 10"/>',PARTIAL:'<circle cx="12" cy="12" r="10"/><path d="M12 2a10 10 0 0 1 0 20z" fill="currentColor"/>',NO_MATCH:'<circle cx="12" cy="12" r="10"/><path d="M15 9l-6 6M9 9l6 6"/>'}[V0.state]||'<circle cx="12" cy="12" r="10"/><path d="M8 12h8"/>')+'</svg>'+esc(V0.label)+(V0.insert?' <small>(insert)</small>':'')+'</span><span class="sub">'+esc(D.reference.name||'')+'</span></div>':'')+
      '</div></div></header>';
    html+=errBanner;
    // Why the sample failed or warns, in QC's own words: some reasons (a second plasmid, most
    // reads disagreeing) showed only as a red chip, with every check passing below it.
    if(v.ready&&!msRun&&v.status!=='PASS'&&v.reasons&&v.reasons.length){
      html+='<div class="'+(v.status==='FAIL'?'whybanner fail':'whybanner')+'"><b>Why '+esc(v.status)+':</b><ul>'+
        v.reasons.map(function(r){return '<li>'+esc(r)+'</li>';}).join('')+'</ul></div>';}
    if(v.ready&&v.settings_note)html+='<div class="infobanner">'+esc(v.settings_note)+'</div>';
    if(v.ready&&v.control&&v.status==='PASS'&&v.note)html+='<div class="infobanner">'+esc(v.note)+'</div>';
    // every homopolymer whose length the reads don't back, when the QC reason (which names
    // three) doesn't already show them all
    var hps=D.homopolymers||[];
    if(v.ready&&hps.length>3)html+='<div class="whybanner"><b>Homopolymer lengths the reads don\'t back ('+hps.length+'):</b><ul>'+
      hps.map(function(h){return '<li>'+esc(h)+'</li>';}).join('')+'</ul>Nanopore reads often miscount runs this long, so these bases are uncertain.</div>';
    // multi-size fan-out still running - several read-length peaks, no expected size, so the
    // pipeline is validating each candidate size. Shown instead of the baseline's frozen
    // spinner so a stuck-looking dominant size doesn't read as a failure.
    if(msRun){
      var msN=D.multisize_running.n||0;
      html+='<div class="candbanner"><b><span class="sp"></span> Multiple possible sizes - still running.</b> '+
        'No expected size was given and the read-length peaks pointed to '+(msN>1?msN+' candidate plasmid sizes':'several candidate plasmid sizes')+
        ', so the pipeline is validating each one. The best result will appear here once the reports finish.</div>';
    }
    // tandem-repeat flag - the assembly is k identical copies of one unit (a concatemer);
    // offer a one-click re-run at the monomer (unit) size to recover the single copy.
    var tan=D.tandem;
    if(tan&&tan.copies>=2){
      var rr=(tan.rerun_url&&location.protocol!=='file:')?
        '<button type="button" class="tan-rerun" onclick="pvRerun(\''+esc(tan.rerun_url)+'\')">Re-run at ~'+n(tan.unit)+'&nbsp;bp</button>':'';
      html+='<div class="tanbanner"><b>⚠ Tandem repeat - the same plasmid duplicated.</b> This '+n(tan.length)+
        '&nbsp;bp assembly is '+tan.copies+'× a ~'+n(tan.unit)+'&nbsp;bp unit (every feature appears '+tan.copies+
        '×) - almost certainly a concatemer / self-ligation, not a unique '+n(tan.length)+'&nbsp;bp plasmid. '+
        'Likely true size <b>~'+n(tan.unit)+'&nbsp;bp</b>. '+rr+'</div>';
    }
    // mixed clone - two plasmid populations co-segregate in the reads, so the single consensus
    // averages them and is a faithful copy of NEITHER. The retraction-grade silent failure.
    var het=D.heterogeneity;
    if(het&&het.mixed){
      html+='<div class="mixbanner"><b>⚠ Mixed clone - two plasmid populations.</b> The reads split into two co-segregating haplotypes ('+esc(het.label||'mixed')+')'+
        (het.n_variable?(' across '+n(het.n_variable)+' positions'):'')+', so this single consensus <b>averages</b> them and is not a faithful copy of either.</div>';
    }
    // where a second plasmid comes from among the run's other plasmids: the portal adds it
    // (window.PV_CROSSCHECK) once the whole run has finished, after this report was baked
    var xc=D.crosscheck||window.PV_CROSSCHECK;
    // a line with a sequence behind it (the second plasmid assembled) links to it: the file
    // beside the report in an export, the download otherwise
    if(xc&&xc.lines&&xc.lines.length){
      html+='<div class="infobanner"><b>Other plasmids in this run.</b> '+
        xc.lines.map(function(l){
          var href=window.PV_BUNDLE?l.file:l.url;
          return esc(l.text)+(href?' (<a href="'+esc(href)+'">FASTA</a>)':'');
        }).join('. ')+'.</div>';
    }
    // structural variant - a read subpopulation carries a large deletion/insertion (a
    // recombinant) that the single consensus averaged away.
    var svv=D.structural;
    if(svv&&svv.detected){
      // red when the reads make it clear (20%+ of spanning reads, 10+ reads, both strands)
      html+='<div class="svbanner'+(svv.confident?' fail':'')+'"><b>⚠ Structural variant - a read subpopulation differs.</b> '+
        esc(svv.label||'a large indel')+
        (svv.fraction?(' is carried by ~'+(svv.fraction*100).toFixed(0)+'% of the reads that span it'):'')+
        (svv.confident
          ?' on both strands, so the sample holds a second molecule (a recombinant, or a shorter plasmid sharing the backbone) that this single consensus does not represent.</div>'
          :', so a recombinant/rearranged molecule is present that this single consensus does not represent.</div>');
    }
    html+=versionPanel(D);
    // polish failure - Medaka failed, so we delivered the un-polished read-anchored draft.
    // Say so loudly: the sequence may carry residual basecalling errors (fail-loud polish).
    var pol=D.polish;
    if(pol&&pol.failed){
      html+='<div class="polbanner"><b>⚠ Un-polished draft.</b> Medaka polishing failed'+
        (pol.note?' ('+esc(pol.note)+')':'')+', so this sequence is the read-anchored consensus '+
        '<b>before</b> Medaka polishing - it may carry residual basecalling errors and is not '+
        'final-polished quality. Re-run once the polishing environment is fixed.</div>';
    }
    // concatemer read-length populations (Feature 12) - monomer/dimer/trimer % of the reads.
    // Shown only when the dimer/trimer fraction is non-trivial (a self-ligation signal); a
    // clean monomer prep needs no banner.
    var cc=D.concatemers;
    if(cc&&cc.ready&&cc.total&&cc.pct&&(cc.pct.dimer>=5||cc.pct.trimer>=5||cc.multimer_flag)){
      html+='<div class="infobanner"><b>Read-length populations.</b> '+
        cc.pct.monomer.toFixed(0)+'% monomer · '+cc.pct.dimer.toFixed(0)+'% dimer · '+
        cc.pct.trimer.toFixed(0)+'% trimer'+
        (cc.pct.higher>=1?(' · '+cc.pct.higher.toFixed(0)+'% ≥4×'):'')+
        ' (estimated from read lengths; concatemers/self-ligation read as dimer+).'+
        (cc.multimer_flag?' A multimer peak was detected in the read lengths.':'')+'</div>';
    }
    // host contamination (Feature 12) - only present when a host reference was supplied.
    var con=D.contamination;
    if(con&&con.ready&&con.frac_host!=null){
      html+='<div class="infobanner"><b>Host contamination.</b> '+(con.frac_host*100).toFixed(1)+
        '% of reads'+((con.removed!=null&&con.reads_in!=null)?(' ('+n(con.removed)+'/'+n(con.reads_in)+')'):'')+
        ' were host-derived and removed before assembly.</div>';
    }
    // multiple candidate sizes (no approx, several read peaks) - ran the pipeline per size.
    // Shown only in the live portal: the row links point at portal routes that don't resolve
    // from a downloaded/exported file, and an exported report is a single plasmid - so an
    // offline (file://) report drops the cross-size table entirely.
    // only candidates that actually assembled - don't list "no assembly" rows
    var cands=(D.size_candidates||[]).filter(function(c){return c.produced&&c.length!=null;});
    // dedup rows by recovered size (two predicted peaks can recover the same plasmid)
    var seenLen={}; cands=cands.filter(function(c){var k=Math.round(c.length/25);
      if(seenLen[k])return false; seenLen[k]=1; return true;});
    if(cands.length>1 && location.protocol!=='file:'){
      var crows=cands.map(function(c){
        // main = RECOVERED size; sub-heading = the predicted (approx) size that was tried
        var rec=n(c.length)+'&nbsp;bp';
        var lbl=c.url?('<a href="'+esc(c.url)+'" target="_blank">'+rec+'</a>'):rec;
        var sub=(c.size!=null)?'<div class="candsub">predicted '+n(c.size)+'&nbsp;bp</div>':'';
        // read-anchored consensus base changes for this recovered size
        var chg='<div class="candsub">'+n(c.ins||0)+' ins · '+n(c.subs||0)+' sub · '+n(c.dels||0)+' del</div>';
        var ag=(c.agreement!=null?(c.agreement*100).toFixed(1)+'%':'-');
        var topo=(c.circular?'circular':'linear');
        if(c.tandem>=2)topo+=' · <span style="color:var(--warn-ink);font-weight:600">tandem '+c.tandem+'×</span>';
        return '<tr'+(c.chosen?' class="chosen"':'')+'><td>'+lbl+(c.chosen?' ✓':'')+sub+chg+'</td>'+
          '<td>'+topo+'</td>'+
          '<td class="num">'+ag+'</td><td class="num">'+n(c.features)+'</td></tr>';
      }).join('');
      html+='<div class="candbanner"><b>Multiple possible sizes.</b> No expected size was given and the '+
        'read-length peaks pointed to more than one size, so the pipeline was run for each; they produced '+
        cands.length+' distinct plasmids (sizes that converged on the same molecule are merged). The best '+
        'result (circular → read agreement → genes) is shown below; open a row for that size’s own report.'+
        '<table class="candtbl"><thead><tr><th>Recovered size</th><th>Topology</th><th>Agreement</th><th>Genes</th></tr></thead><tbody>'+
        crows+'</tbody></table></div>';
    }
    // pipeline progress - vertical stepper (green done · teal active · grey pending).
    // The active step shows a live-ticking timer in its own time slot: it counts up
    // from 0 (elapsed minus the summed durations of the finished steps), so when it
    // completes its time freezes there and the next step starts ticking from 0.
    var doneSum=0,hasActive=false;
    if(D.progress&&D.progress.length){var st='',act=true,past=false,failed=false;
      D.progress.forEach(function(s){
        // On a hard error D._done is set, but the steps didn't really all finish: show green
        // up to the last completed step, RED at the step it died on, and grey the rest as
        // "not reached" - instead of falsely painting everything done.
        var isDone=s.done||(D._done&&!errored);
        var c;
        if(isDone)c='done';
        else if(errored)c=failed?'skipped':(failed=true,'failed');
        else if(act&&!s.done){act=false;c='active';}
        else c='pending';
        var tm='';
        if(c==='active'){tm='<span class="stime" id="pv-steptime"></span>';hasActive=true;past=true;}
        else if(c==='failed'){tm='<span class="stime">failed here</span>';past=true;}
        else if(isDone&&s.seconds!=null){tm='<span class="stime">'+dur(s.seconds)+'</span>';}
        if(!past&&isDone&&s.seconds!=null)doneSum+=s.seconds;
        st+='<div class="step '+c+'"><i class="node"></i><span class="lbl">'+esc(s.label)+'</span>'+tm+'</div>';});
      var eta=(D.eta!=null)?' <span class="etaline">· ETA <b id="pv-eta">'+dur(D.eta)+'</b> left</span>':'';
      // Step-timing waterfall (profiling) - offered as an icon once the run is done.
      var wf=(D.timeline&&D._done)?buildWaterfall(D.timeline):'';
      var wfOpen=!!(wf&&window.__pvWfOpen);
      var wfBtn=wf?'<button type="button" class="wf-toggle" title="Step timing profile" aria-label="Step timing profile" aria-expanded="'+wfOpen+'" aria-controls="pv-waterfall" onclick="pvToggleWaterfall(this)"><svg aria-hidden="true" focusable="false" viewBox="0 0 16 16" width="12" height="12" fill="currentColor"><rect x="1" y="2" width="9" height="2.4" rx="1"/><rect x="3" y="6.8" width="12" height="2.4" rx="1"/><rect x="1" y="11.6" width="6" height="2.4" rx="1"/></svg></button>':'';
      var wfDiv=wf?'<div class="waterfall" id="pv-waterfall"'+(wfOpen?'':' hidden')+'>'+wf+'</div>':'';
      if(D._done&&!errored){
        // finished: one line, the total, with the steps folded under the heading
        var sOpen=!!window.__pvStepsOpen;
        html+='<div class="steps fin"><div class="steptop"><h2><button type="button" class="steps-tog" aria-expanded="'+sOpen+'" aria-controls="pv-steps" onclick="pvToggleSteps(this)">'+
          'Pipeline progress <span class="steps-n">'+D.progress.length+' steps</span></button></h2>'+
          (D.elapsed!=null?'<span class="steptotal-r"><span>Total elapsed</span>'+wfBtn+'<b id="pv-elapsed">'+dur(D.elapsed)+'</b></span>':'')+'</div>'+
          '<div class="stepgrid" id="pv-steps"'+(sOpen?'':' hidden')+'>'+st+'</div>'+wfDiv+'</div>';
      } else {
        var tot=(D.elapsed!=null)?'<div class="steptotal"><span>Total elapsed'+eta+'</span><span class="steptotal-r">'+wfBtn+'<b id="pv-elapsed">'+dur(D.elapsed)+'</b></span></div>':'';
        html+='<div class="steps"><h2>Pipeline progress</h2><div class="stepgrid">'+st+'</div>'+tot+wfDiv+'</div>';
      }}
    // meta
    var vd=D.verdict||{};
    var vtxt=vd.ready?(vd.status||'-'):'In progress';
    var vcol=vd.status==='PASS'?'#1B7B50':vd.status==='WARN'?'#8A5A00':vd.status==='FAIL'?'#C0392B':'#5C6E6B';
    html+='<div class="meta">'+
      '<div class="cell"><div class="k">Sample</div><div class="v">'+esc(s.alias||s.barcode||'-')+'</div></div>'+
      '<div class="cell"><div class="k">Barcode</div><div class="v">'+esc(s.barcode||'-')+'</div></div>'+
      '<div class="cell"><div class="k">QC verdict</div><div class="v" style="color:'+vcol+';font-weight:700">'+esc(vtxt)+'</div></div>'+
      (V0?'<div class="cell"><div class="k">Validation</div><div class="v" style="color:'+({MATCH:'#1B7B50',DIFFERS:'#3D5A80',PARTIAL:'#8A5A00',NO_MATCH:'#C0392B'}[V0.state]||'#5C6E6B')+';font-weight:700">'+esc(V0.label)+'</div></div>':'')+
      '<div class="cell"><div class="k">Expected size</div><div class="v">'+(s.expected_size?n(s.expected_size)+' bp':'-')+'</div></div>'+
      '<div class="cell"><div class="k">Run</div><div class="v">'+esc(s.run||'-')+'</div></div>'+
      (s.client?'<div class="cell"><div class="k">Client</div><div class="v">'+esc(s.client)+'</div></div>':'')+
      (s.finished?'<div class="cell"><div class="k">Finished</div><div class="v">'+esc(s.finished)+'</div></div>':'')+
      ((D.provenance||{}).plasvalidate?'<div class="cell"><div class="k">PlasValidate</div><div class="v">'+esc(D.provenance.plasvalidate)+'</div></div>':'')+
      '</div>';
    html+=refSummary(D.reference,vd.ready);
    // which report sections to render (display follows the config selection; a stage may
    // have run for another section's sake yet still be hidden here)
    var SEC=D.sections||{read_qc:true,assembly:true,annotation:true,base_support:true};
    // glance (assembly summary metrics)
    var g=D.glance||{};
    if(SEC.assembly){ if(g.ready){
      var ratio=(g.length&&g.expected)?((g.length/g.expected-1)*100):null;
      // the sizes its long homopolymers' reads allow (a poly-A tail read over a few lengths)
      var SR=D.size_range,srTxt=(SR&&SR.length===2)?(n(SR[0])+'–'+n(SR[1])+' bp if long runs are miscounted'):'';
      var lenFoot=[ratio!=null?(ratio>=0?'+':'')+ratio.toFixed(1)+'% vs expected':'',srTxt].filter(Boolean).join(' · ');
      var RSQ_TIP='How strongly the reads back each base of the delivered sequence: -10 log10 of the share of reads that disagree there (another base, a missing base, or an extra base after it). It is capped by the depth (Q33 at 2,000 reads). It is not Medaka\'s quality, so it can\'t be compared number for number with EPI2ME\'s mean quality.';
      html+='<div class="glance">'+
        stat('Assembled length',n(g.length)+' <small>bp</small>',lenFoot,ratio!=null&&Math.abs(ratio)<=20)+
        stat('Topology',g.circular?'Circular':'Linear','',g.circular)+
        stat('Sequencing depth',(g.depth?n(Math.round(g.depth)):'-')+'<small>×</small>','all passing reads')+
        stat('Expected size',g.expected?n(g.expected)+' <small>bp</small>':'-','')+
        stat('Read quality','Q'+(g.mean_q?g.mean_q.toFixed(1):'-'),'mean')+
        // read-support quality (1.3.1): PlasValidate's own pileup on the delivered sequence
        (D.read_support_quality!=null?stat('Read-support quality','Q'+Number(D.read_support_quality).toFixed(1),'mean, from the reads',false,RSQ_TIP):'')+
        (SEC.annotation?stat('Features',g.features_n!=null?n(g.features_n):'-',''):'')+
        stat('Copy number',(g.copies||1)+'<small>×</small>',(g.copies||1)>=2?'tandem':'single unit',(g.copies||1)<2)+
        stat('Orientation',esc(g.orientation||'as assembled'),'')+'</div>';
    } else html+='<div style="padding:22px 34px 4px">'+waiting('assembling - summary metrics pending','Assembly')+'</div>'; }
    // Build sections into an array so numbers stay contiguous when one is omitted.
    var secs=[];
    // reads
    var rd=D.reads||{};
    if(SEC.read_qc) secs.push(['Sequencing summary','basecalled reads, after quality filter', rd.ready?
      ('<div class="grid2">'+histSVG(rd)+'<div class="rows">'+
        row('Reads passing filter',n(rd.reads_out)+' / '+n(rd.reads_in)+(rd.frac_kept?'  ('+(rd.frac_kept*100).toFixed(1)+'%)':''))+
        row('Mean read quality','Q'+(rd.mean_q?rd.mean_q.toFixed(1):'-'))+
        row('Mean read length',(rd.mean_len?rd.mean_len.toFixed(0):'-')+' bp')+
        row('Total yield',(rd.yield_mb||'-')+' Mb')+
        row('Predicted plasmid size',rd.predicted?n(rd.predicted)+' bp':'-')+
        (rd.purity!=null?row('Plasmid purity',(rd.purity*100).toFixed(1)+'% of '+n(rd.purity_n)+' plasmid-length reads are this plasmid',
          'Plasmid-length reads the delivered sequence explains end to end. A second plasmid, a mixed prep or very noisy reads lower it.'):'')+
        (rd.nonplasmid!=null?row('Non-plasmid reads',(rd.nonplasmid*100).toFixed(1)+'% of '+n(rd.nonplasmid_n)+' reads checked'+
          (rd.ecoli!=null?' (E. coli '+(rd.ecoli*100).toFixed(1)+'%, other '+(Math.max(0,rd.nonplasmid-rd.ecoli)*100).toFixed(1)+'%)':''),
          'Reads that barely align to this plasmid at all: host chromosome, fragments, other DNA. E. coli is measured against the K-12 MG1655 genome. Informative only; it does not change the verdict.'):'')+
      '</div></div>'):waiting('waiting for read QC','Read QC')]);
    // subsampling - full-length window, coverage, predicted vs expected
    var ss=D.subsampling||{};
    if(SEC.assembly) secs.push(['Subsampling','coverage-targeted draw from the full-length reads', ss.ready?
      ('<div class="grid2">'+histSVG(rd,ss.band,true)+'<div class="rows">'+
        row('Predicted size',ss.predicted?n(ss.predicted)+' bp':'-')+
        row('Expected size',ss.expected?n(ss.expected)+' bp':'<span style="color:var(--muted)">not provided</span>')+
        row('Full-length reads in window',n(ss.reads_in_window)+' of '+n(ss.reads_out))+
        row('Coverage available',ss.cov_available!=null?ss.cov_available.toFixed(0)+'× ('+n(ss.reads_in)+' passing reads)':'-',
          'The maximum depth from all usable reads (total read bases ÷ plasmid size) - the ceiling, not a target.')+
        row('Coverage used / subsample',ss.cov_used!=null?ss.cov_used.toFixed(0)+'×':'-',
          'The fold-depth each independent subsample is downsampled to (the assembly target).')+
        (function(){var d=ss.cov_distinct,u=ss.cov_used;var lo=(d!=null&&u!=null&&d<2*u);
          return row('Distinct coverage (all subsamples)',d!=null?('<span style="'+(lo?'color:var(--warn-ink);font-weight:600':'')+'">'+d.toFixed(0)+'×'+(lo?' - reads reused':'')+'</span>'+(ss.unique_reads!=null?' <span style="color:var(--muted)">('+n(ss.unique_reads)+' distinct reads)</span>':'')):'-',
            'Depth of the UNION of reads across all subsamples - the honest independent-support ceiling. If it barely exceeds the per-subsample figure, the subsamples reused the same reads.');})()+
        row('Subsamples',(ss.subsamples||'-')+' × '+(ss.coverage?ss.coverage.toFixed(0):'-')+'× (independent draws, overlapping)')+
        row('Reads per subsample',esc(ss.reads_per_sub||'-'))+
      '</div></div>'):waiting('waiting for subsampling','Subsampling')]);
    // assembly
    var a=D.assembly||{};
    if(SEC.assembly) secs.push(['Assembly &amp; consensus',a.method||'replicate assemblies · reconciled to a consensus', a.ready?
      ('<div class="grid2"><div class="rows">'+
        row('Assembler',esc(D.assembler||'-'))+row('Length agreement',esc(a.agreement_text||a.agreement||'-'))+
        row('Consensus polishing',(D.polish&&D.polish.failed)?('<span style="color:var(--warn-ink);font-weight:600">failed: un-polished draft delivered</span>'+(D.polish.note?' ('+esc(D.polish.note)+')':'')):('Medaka · '+esc((D.polish&&D.polish.model)||'r1041 sup v5')+((D.polish&&D.polish.reads_sampled)?' · '+(+D.polish.reads_sampled).toLocaleString()+'-read sample':'')))+
        row('Terminal overlap trimmed',(a.trimmed||0)+' bp')+
        row('Final topology',a.circular?'<span class="pill g">circular</span>':'<span class="pill">linear</span>')+
      '</div><div><div class="stat" style="border:none;padding:0;background:none"><div class="lab" style="margin-bottom:8px">Per-subsample assemblies</div><div class="subs">'+
        (a.sub_lengths||[]).map(function(x,i){var nm=(a.sub_names||[])[i]||('#'+(i+1));
          if(x==null)return '<span class="sub nocontig" title="'+esc(nm)+'">'+esc(nm)+' · no contig</span>';
          var win=parseInt(x,10)===a.length;return '<span class="sub'+(win?' win':'')+'" title="'+esc(nm)+'">'+esc(nm)+' · '+esc(x)+' bp'+(win?' ✓':'')+'</span>';}).join('')+
      '</div><div class="sublegend"><span class="ck">✓</span> length matches the reconciled consensus ('+n(a.length)+'&nbsp;bp) · each chip is one draft (hover for its id)</div></div></div></div>'):waiting('waiting for assembly','Assembly')]);
    // read-anchored consensus - every window read realigned to the consensus
    var rf=D.refinement||{};
    var grew=(rf.draft_length!=null&&rf.length!=null)?(rf.length-rf.draft_length):null;
    var lenStr=(rf.draft_length!=null?n(rf.draft_length):'-')+' → '+(rf.length!=null?n(rf.length):'-')+' bp'+
      (grew!=null&&grew!==0?' <span style="color:'+(grew>0?'var(--accent-ink)':'var(--warn-ink)')+'">('+(grew>0?'grew '+n(grew):'shrank '+n(-grew))+' bp)</span>':'');
    // which reads refine realigned, from the run's own settings (older runs didn't record them)
    var P=D.params||{};
    var rfReads=(P.refine_selection==='v3'&&P.refine_strand_x)?
        'a subsample of whole-plasmid reads from both strands (about '+n(Math.round(P.refine_strand_x))+'x each, in a fixed random order)':
      (P.refine_selection==='file'&&P.refine_max_coverage)?
        'the first reads in the file, up to about '+n(Math.round(P.refine_max_coverage))+'x':
        'a subsample of the reads';
    if(SEC.assembly) secs.push(['Read-anchored consensus','the reconciled draft realigned against '+rfReads+', majority-called with indels (can grow/shrink) - then handed to Medaka polishing', rf.ready?
      ('<div class="grid2">'+agreementSVG(rf)+'<div class="rows">'+
        row('Consensus length',lenStr)+
        row('Reads realigned',n(rf.reads_used)+' of '+n(rf.reads_in_window)+' in window')+
        row('Mean agreement',rf.mean_agreement!=null?(rf.mean_agreement*100).toFixed(1)+'%':'-')+
        row('Lowest agreement',rf.min_agreement!=null?(rf.min_agreement*100).toFixed(1)+'%':'-')+
        row('Base changes',n(rf.subs)+' sub · +'+n(rf.inserted_bp)+' ins · −'+n(rf.deleted_bp)+' del bp')+
        row('Average coverage',rf.mean_depth!=null?rf.mean_depth.toFixed(0)+'× across the consensus':'-')+
        row('Seam trimmed',n(rf.trimmed)+' bp')+
      '</div></div>'):waiting('waiting for read consensus','Read-anchored consensus')]);
    // Plasmid map, then the per-base read support, then pLannotate's table: one panel, so the
    // map pans the read support and the read support shows where it is on the map. Then, with
    // a reference, the alignment to it. (Annotation or read support switched off in
    // the configuration drops its part.)
    var vf=D.verification||{};
    if(D.map&&D.map.features)D.map.features.forEach(function(f,i){f._i=i;});
    var mapPart='',tblPart='',svPart='';
    if(SEC.annotation){
      if(D.map&&D.map.ready){
        mapPart='<div class="mapbox">'+mapSVG(D.map,D)+'</div>';
        tblPart='<div style="overflow-x:auto">'+ftable(D.map)+'</div>';
      } else if(D.map&&D.map.done){
        // annotation finished but found nothing - a clear "no genes" state, not a spinner
        mapPart='<div class="nogenes"><b>No genes annotated.</b> pLannotate found no recognisable features in the recovered sequence - it is likely not a valid plasmid (a mis-assembly, or not a plasmid at all). See the QC checklist.</div>';
      } else {
        mapPart=waiting('waiting for annotation','Annotation');
      }
    }
    if(SEC.base_support){
      svPart=(D.support&&D.support.ready)?('<div class="svbox">'+supportViewer(D)+'</div>'):waiting('waiting for base support','Base support');
    }
    var hpPart=hpTable(D);
    if(SEC.annotation||SEC.base_support){
      tblPart+=hpPart;
      var title=SEC.annotation&&SEC.base_support?'Plasmid map, read support &amp; annotation':(SEC.annotation?'Plasmid map &amp; annotation':'Read support');
      var hint=(SEC.annotation&&SEC.base_support)?'click the map or a feature to move the read support there · pLannotate · SnapGene'
        :(SEC.annotation?'pLannotate · SnapGene · hover a row to locate it on the map':'per-base read support across the recovered sequence');
      secs.push([title,hint,mapPart+svPart+tblPart]);
    }
    // with a cut site: how much of the sample was cut there (information only)
    var linPart=linSection(D);
    if(linPart)secs.push(['Linearisation',linPart[0],linPart[1]]);
    // the alignment to the reference - ONLY when a reference was supplied (variants ran)
    if(vf.ready&&vf.has_reference)secs.push(['Alignment to the reference',
      (D.reference&&D.reference.name?esc(D.reference.name)+' · ':'')+'circular-aware alignment · click a difference to see its reads',alignSection(D)]);
    // the insert between the primers (with --primers): a label, no verdict
    var insPart=insertSection(D);
    if(insPart)secs.push(['Insert','found by its primers on both strands · it changes no verdict',insPart]);
    // qc checklist
    var ck=D.checks||{};
    secs.push(['QC checklist', vf.has_reference?'automated - assembly and sample quality; the design is the Validation above':'automated - assembly and sample quality',
      ck.ready?('<div class="checks">'+ck.items.map(function(i){return '<div class="check">'+ckIcon(i[2])+'<div><div class="t">'+esc(i[0])+'</div><div class="d">'+esc(i[1])+'</div></div></div>';}).join('')+'</div>'):waiting('pending assembly','QC checklist')]);
    // details - folds that say more about the sequence (the dot plot), none of it a check
    var detPart=detailsSection(D);
    if(detPart)secs.push(['Details','more about this sequence · none of it changes the verdict','<div class="folds">'+detPart+'</div>']);
    // deliverables - served by the portal, links to its downloads; opened as a saved file
    // (file://), links to the files beside it in an export (window.PV_BUNDLE), or else the
    // sequence and its reverse complement as FASTA made here, from the report's own data.
    var dl=D.deliverables||{};
    if(location.protocol==='file:'){
      if(window.PV_BUNDLE&&dl.ready){
        secs.push(['Deliverables','the files beside this report in the export',
          '<div class="dls">'+dl.files.map(function(f){return '<a class="dl" href="'+esc(encodeURIComponent(f.name))+'"><span class="ext">'+esc(f.ext)+'</span><span><span class="nm">'+esc(f.name)+'</span><br><span class="ds">'+esc(f.desc)+'</span></span></a>';}).join('')+'</div>']);
      } else if(D.support&&D.support.ready&&D.support.seq){
        secs.push(['Deliverables','made from this report, as it is opened from a file',
          '<div class="dls"><a class="dl" href="#" data-fasta="fwd"><span class="ext">FASTA</span><span><span class="nm">'+esc(s.alias||s.barcode||'plasmid')+'.fasta</span><br><span class="ds">the sequence</span></span></a>'+
          '<a class="dl" href="#" data-fasta="rc"><span class="ext">FASTA</span><span><span class="nm">'+esc(s.alias||s.barcode||'plasmid')+'.revcomp.fasta</span><br><span class="ds">read from the other strand</span></span></a></div>'+
          '<div class="dl-rc"><span>The GenBank, map and feature table are in the run\'s export, or on its page.</span></div>']);
      }
    } else {
      secs.push(['Deliverables','alias-named, ready for SnapGene / Benchling',
        dl.ready?('<div class="dls">'+dl.files.map(function(f){var a=f.url?(' href="'+esc(f.url)+'" target="_blank"'):'';return '<a class="dl"'+a+'><span class="ext">'+esc(f.ext)+'</span><span><span class="nm">'+esc(f.name)+'</span><br><span class="ds">'+esc(f.desc)+'</span></span></a>';}).join('')+'</div>'+
          // the same files turned round, for a design written the other way round
          ((dl.revcomp||[]).some(function(f){return f.url;})?'<div class="dl-rc">Reverse complement: '+dl.revcomp.filter(function(f){return f.url;}).map(function(f){
            return '<a href="'+esc(f.url)+'">'+esc(f.ext==='GBK'?'GenBank':f.ext)+'</a>';}).join(' · ')+
            ' <span>the same files read from the other strand, features kept (free SnapGene can\'t flip a sequence on import)</span></div>':''))
          :waiting('files generated on completion','Deliverables')]);
    }

    secs.forEach(function(sc,i){ html+=sec(('0'+(i+1)).slice(-2), sc[0], sc[1], sc[2]); });
    // footer - the methods paragraph and provenance rows are built from the run's own
    // records by generate_report (so the wording is tested there), and only rendered here.
    var M=D.methods||{};
    if(M.text){
      html+='<div class="foot-note"><b>Methods &amp; provenance.</b> '+esc(M.text)+
        '<div class="grid">'+(M.rows||[]).map(function(r){
          return '<span><b>'+esc(r[0])+'</b> · <span class="prov">'+esc(r[1])+'</span></span>';}).join('')+
        '</div></div>';
    }

    html+='<div class="ruo">For research use only.</div>';
    // what had the focus, and the search typed, come back after the page is rebuilt
    var ae=document.activeElement,fid=(ae&&ae.id&&sheet.contains(ae))?ae.id:null,
        sq=document.getElementById('sv-q'),qv=sq?sq.value:'',qs=sq?[sq.selectionStart,sq.selectionEnd]:null,
        qi=document.getElementById('sv-qinfo'),qit=qi?qi.textContent:'';
    sheet.innerHTML=html;

    // Wire up the base-support viewer (zoom/pan + the map's window arc) once the DOM is in.
    if(window.svInit)window.svInit(D);
    sq=document.getElementById('sv-q');
    if(sq&&qv){sq.value=qv;var qi2=document.getElementById('sv-qinfo');if(qi2)qi2.textContent=qit;
      var many=!!(window.__sv&&window.__sv.hits&&window.__sv.hits.length>1);
      ['sv-prev','sv-next'].forEach(function(id){var b=document.getElementById(id);if(b)b.disabled=!many;});}
    if(fid){var fe=document.getElementById(fid);
      if(fe&&fe.focus){try{fe.focus({preventScroll:true});}catch(_){fe.focus();}
        if(fe===sq&&qs)try{sq.setSelectionRange(qs[0],qs[1]);}catch(_){}}}
    // the tab's title names the sample and its verdict
    // (1.3.5) and, with a design, its Validation after it: each on its own
    var vword=msRun?'In progress':(D.error?'Error':(v.ready?(v.status||'-')+(V0?' · '+V0.label:''):'In progress'));
    document.title='PlasValidate · '+(s.alias||s.barcode||'Sample')+' · '+vword;
    // a screen reader hears the live report move on: the step it is on, then the verdict
    var stEl=document.getElementById('pv-status'),act=(D.progress||[]).filter(function(p){return !p.done;})[0];
    var said=msRun?'Validating several sizes':(D.error?'The run stopped with an error':(v.ready?'Verdict: '+(v.status||'-')+(V0?'. Validation: '+V0.label:''):
      (act?'Step: '+act.label:'In progress')));
    if(stEl&&window.__pvSaid!=null&&said!==window.__pvSaid)stEl.textContent=(s.alias||s.barcode||'')+': '+said;
    window.__pvSaid=said;
    // a saved report's FASTA downloads, made in the browser from the sequence it holds
    document.querySelectorAll('[data-fasta]').forEach(function(a){
      a.onclick=function(ev){ev.preventDefault();
        var q=D.support.seq,rc=a.getAttribute('data-fasta')==='rc';if(rc)q=revcomp(q);
        var name=(s.alias||s.barcode||'plasmid').replace(/[^A-Za-z0-9_.-]/g,'_');
        var txt='>'+name+(rc?' reverse complement':'')+'\n'+q.match(/.{1,60}/g).join('\n')+'\n';
        var t=document.createElement('a');t.href='data:text/plain;charset=utf-8,'+encodeURIComponent(txt);
        t.download=name+(rc?'.revcomp':'')+'.fasta';
        document.body.appendChild(t);t.click();t.remove();};
    });
    // the reference summary's one-click validation report posts to the portal path it was given
    var rf=document.querySelector('.rs-form'),RV=window.PV_VALIDATION;
    if(rf&&RV&&RV.make_url&&RV.make_url.charAt(0)==='/')rf.action=RV.make_url;

    // Annotation descriptions clamp to 3 lines; add a "view more" toggle only where the
    // text actually overflows (re-runs each render, so re-check after every innerHTML set).
    document.querySelectorAll('.ftbl .fdesc').forEach(function(el){
      if(el.scrollHeight<=el.clientHeight+2)return;
      var b=document.createElement('button');b.type='button';b.className='fmore';b.textContent='view more';
      b.setAttribute('aria-expanded','false');if(el.id)b.setAttribute('aria-controls',el.id);
      b.onclick=function(ev){ev.stopPropagation();var ex=el.classList.toggle('expanded');
        b.textContent=ex?'view less':'view more';b.setAttribute('aria-expanded',String(ex));};
      el.parentNode.insertBefore(b,el.nextSibling);
    });

    // Live clocks: re-base from the server's real elapsed on every render, then
    // advance locally each second (drift-corrected - no clock-sync needed). Drives
    // the total, the active step's ticking timer, and the ETA countdown; all freeze
    // once the pipeline is done.
    window.__pv={e:D.elapsed,t:(window.performance&&performance.now)?performance.now():Date.now(),
      done:!!D._done,doneSum:doneSum,hasActive:hasActive,eta:D.eta};
    function pvTick(){
      var s=window.__pv; if(!s||s.e==null) return;
      var mono=(window.performance&&performance.now)?performance.now():Date.now();
      var live=s.done?s.e:(s.e+(mono-s.t)/1000);
      var el=document.getElementById('pv-elapsed'); if(el)el.textContent=dur(live);
      var stp=document.getElementById('pv-steptime'); if(stp&&s.hasActive)stp.textContent=dur(Math.max(0,live-(s.doneSum||0)));
      var et=document.getElementById('pv-eta');
      if(et){var e2=(s.done||s.eta==null)?null:Math.max(0,s.eta-(live-s.e));et.textContent=e2==null?'-':dur(e2);}
    }
    pvTick();
    if(!window.__pvTick)window.__pvTick=setInterval(pvTick,1000);
  };

  function stat(lab,big,foot,ok,tip){return '<div class="stat"'+(tip?' title="'+esc(tip)+'"':'')+'><div class="lab">'+esc(lab)+'</div><div class="big num'+(ok?' ok':'')+'">'+big+'</div>'+(foot?'<div class="foot'+(ok?' ok':'')+'">'+esc(foot)+'</div>':'<div class="foot"></div>')+'</div>';}
  function row(k,v,tip){return '<div class="row"><span class="k'+(tip?' rk-tip':'')+'"'+(tip?' title="'+esc(tip)+'"':'')+'>'+esc(k)+'</span><span class="v">'+v+'</span></div>';}

  // hover a feature table row -> spotlight its arc+label, dim the rest so
  // overlapping labels become readable
  window.pvToggleWaterfall=function(b){
    var w=document.getElementById('pv-waterfall'); if(!w)return;
    b=b||document.querySelector('[aria-controls="pv-waterfall"]');
    w.hidden=!w.hidden; window.__pvWfOpen=!w.hidden;
    if(b)b.setAttribute('aria-expanded',String(!w.hidden));
  };
  // a finished run's steps, folded under its total
  window.pvToggleSteps=function(b){
    var g=document.getElementById('pv-steps'); if(!g||!b)return;
    g.hidden=!g.hidden; window.__pvStepsOpen=!g.hidden;
    b.setAttribute('aria-expanded',String(!g.hidden));
  };

  // Tandem re-run: set the monomer size + re-queue this sample (portal only).
  window.pvRerun=function(url){
    if(!confirm('Re-queue this sample at the corrected (monomer) size?'))return;
    fetch(url,{method:'POST'}).then(function(r){return r.json().catch(function(){return {ok:r.ok};});})
      .then(function(d){if(d&&d.ok){location.reload();}else{alert('Re-run failed'+(d&&d.error?': '+d.error:''));}})
      .catch(function(){alert('Re-run failed');});
  };

  window.hl=function(i,on){
    document.querySelectorAll('.pmap .farc').forEach(function(e){e.style.opacity=on?'0.15':'';});
    document.querySelectorAll('.pmap text[id^="flbl-"]').forEach(function(e){e.style.opacity=on?'0.12':'';});
    var a=document.getElementById('feat-'+i); if(a){a.style.opacity=on?'1':'';a.setAttribute('stroke-width',on?15:9);}
    var l=document.getElementById('flbl-'+i); if(l){l.style.opacity=on?'1':'';l.setAttribute('font-weight',on?'700':'500');l.setAttribute('fill',on?'#0B6E64':'#20302E');}
    var r=document.getElementById('frow-'+i); if(r)r.style.background=on?'var(--accent-soft)':'';
  };

  // #pos=1234 (or #pos=1234,3 for three bases) opens the read support there: the Compare
  // page links each difference to it (#39). reporting.HASH_GOTO_JS adds the same to reports
  // baked before this was.
  window.pvHashGoto=function(){
    var m=/(?:^#|&)pos=(\d+)(?:,(\d+))?/.exec(location.hash||'');if(!m)return;
    var tries=0;(function go(){
      if(window.__sv&&window.svDraw){window.pvGoto(parseInt(m[1],10)-1,parseInt(m[2]||'1',10));return;}
      if(++tries<50)setTimeout(go,200);})();
  };
  window.addEventListener('hashchange',window.pvHashGoto);
  if(document.readyState==='complete')setTimeout(window.pvHashGoto,0);
  else window.addEventListener('load',window.pvHashGoto);

  /*__BOOT__*/
})();
