const buttons=[...document.querySelectorAll('.tabs button')];
function change(n){
 buttons.forEach((b,i)=>b.setAttribute('aria-pressed',String(i===n)));
 document.querySelector('#totals').hidden=n===1;
 document.querySelector('#pairs').hidden=n===0;
}
buttons.forEach((b,i)=>b.onclick=()=>change(i));
document.querySelector('#reveal').onclick=()=>{change(1);document.querySelector('#pairs h2').focus()};
