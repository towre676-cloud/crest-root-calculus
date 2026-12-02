import {job} from './draw.mjs';
const [s='0',k='0',mode='superimposed',field='quadratic',deg='2',g='2']=process.argv.slice(2);
console.log(JSON.stringify(job(Number(s),Number(k),mode,field,Number(deg),Number(g)),null,2));
