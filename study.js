const buttons=[...document.querySelectorAll('article .tabs button')];
function change(n){
 buttons.forEach((b,i)=>b.setAttribute('aria-pressed',String(i===n)));
 document.querySelector('#totals').hidden=n===1;
 document.querySelector('#pairs').hidden=n===0;
}
buttons.forEach((b,i)=>b.onclick=()=>change(i));
document.querySelector('#reveal').onclick=()=>{change(1);document.querySelector('#pairs h2').focus()};

const data={"0pairedAtlas": [6, 101, 0.0594059405940594], "0pairedLegacy": [7, 101, 0.06930693069306931], "0availableAtlas": [12, 165, 0.07272727272727272], "0availableLegacy": [7, 115, 0.06086956521739131], "1pairedAtlas": [56, 184, 0.30434782608695654], "1pairedLegacy": [59, 184, 0.32065217391304346], "1availableAtlas": [69, 266, 0.2593984962406015], "1availableLegacy": [62, 198, 0.31313131313131315], "pairedAtlas": [24.494188549289714, 16.45575933075933, 32.49134349707488], "pairedLegacy": [25.134524321997414, 16.70962378843317, 33.28735491886904], "availableAtlas": [18.66712235133288, 12.030065103040789, 25.391064022578124], "availableLegacy": [25.226174791392186, 17.325973700969655, 32.84563020307343], "pairedChange": [-0.6403357727077008, -8.218647022744946, 7.065259385669415], "availableChange": [-6.5590524400593075, -14.233218348175644, 0.952965010677993], "eligibilityShift": [-5.918716667351607, -10.834228084271691, -1.1799460151902699]};
const tabs=[...document.querySelectorAll('#selection button')]
function stage(i){
 const k=i?'available':'paired'
 tabs.forEach((b,j)=>b.setAttribute('aria-pressed',String(i===j)))
 const rows=['Legacy','Atlas']
 const groups=document.getElementById('groups')
 const bars=document.getElementById('bars')
 groups.innerHTML=rows.map(label=>'<tr><th>'+label+'</th>'+[0,1].map(s=>{const [n,total]=data[s+k+label];return '<td>'+n+'/'+total+'</td>'}).join('')+'</tr>').join('')
 bars.innerHTML=rows.map((label,j)=>{const v=data[k+label][0];return '<div class="bar '+(j?'second':'')+'" style="width:'+(100*v/30)+'%">'+label+' <strong>'+v.toFixed(2)+'</strong></div>'}).join('')
 document.getElementById('descr').textContent=i?'313 Legacy patients and 431 Atlas patients have a recorded indicator and stage.':'The same 285 people contribute to each release.'
 document.getElementById('delta').textContent='Atlas minus Legacy   '+data[k+'Change'][0].toFixed(2)+' points'
}
tabs.forEach((b,i)=>b.onclick=()=>stage(i))
stage(0)
