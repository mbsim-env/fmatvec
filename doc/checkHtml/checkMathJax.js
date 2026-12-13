// load mathjax-full modules or return with a warning message
var mathjax;
var TeX;
var SVG;
var liteAdaptor;
var RegisterHTMLHandler;
try {
  mathjax = require("mathjax-full/js/mathjax.js").mathjax;
  TeX = require("mathjax-full/js/input/tex.js").TeX;
  SVG = require("mathjax-full/js/output/svg.js").SVG;
  liteAdaptor = require("mathjax-full/js/adaptors/liteAdaptor.js").liteAdaptor;
  RegisterHTMLHandler = require("mathjax-full/js/handlers/html.js").RegisterHTMLHandler;
  require("mathjax-full/js/input/tex/ams/AmsConfiguration.js");
  require("mathjax-full/js/input/tex/newcommand/NewcommandConfiguration.js");
  require("mathjax-full/js/input/tex/boldsymbol/BoldsymbolConfiguration.js");
}
catch(ex) {
  console.log("Warning: Skipping MathJax check. nodejs module mathjax-full not found in NODE_PATH.");
  process.exitCode=0;
  return;
}

console.log("MathJax checking using nodejs module mathjax-full of files:");
for(var i in process.argv) {
  if(i==0 || i==1)
    continue;
  console.log(process.argv[i]);
}

// load standard modules
var fs=require('fs');

// configuration
var inlineMath=[['\\(','\\)']];
var displayMath=[['\\[','\\]']];
var macroDefinitions = [
  '\\newcommand{\\dd}{\\mathrm{d}}',
  '\\newcommand{\\vM}{\\boldsymbol{M}}',
  '\\newcommand{\\vK}{\\boldsymbol{K}}',
  '\\newcommand{\\vD}{\\boldsymbol{D}}',
  '\\newcommand{\\vW}{\\boldsymbol{W}}',
  '\\newcommand{\\vV}{\\boldsymbol{V}}',
  '\\newcommand{\\vJ}{\\boldsymbol{J}}',
  '\\newcommand{\\vF}{\\boldsymbol{F}}',
  '\\newcommand{\\vq}{\\boldsymbol{q}}',
  '\\newcommand{\\vu}{\\boldsymbol{u}}',
  '\\newcommand{\\vx}{\\boldsymbol{x}}',
  '\\newcommand{\\vg}{\\boldsymbol{g}}',
  '\\newcommand{\\vz}{\\boldsymbol{z}}',
  '\\newcommand{\\vh}{\\boldsymbol{h}}',
  '\\newcommand{\\vs}{\\boldsymbol{s}}',
  '\\newcommand{\\vr}{\\boldsymbol{r}}',
  '\\newcommand{\\vv}{\\boldsymbol{v}}',
  '\\newcommand{\\vLambda}{\\boldsymbol{\\Lambda}}',
  '\\newcommand{\\vlambda}{\\boldsymbol{\\lambda}}',
].join('');

var adaptor=liteAdaptor();
RegisterHTMLHandler(adaptor);
var tex=new TeX({packages: ['base', 'ams', 'newcommand', 'boldsymbol']});
var html=mathjax.document('', {
  InputJax: tex,
  OutputJax: new SVG(),
});

// loop over all arguments
for(var i in process.argv) {
  if(i==0 || i==1)
    continue;
  processFileOrDir(process.argv[i]);
}

// handle file or directory path
function processFileOrDir(path) {
  var s=fs.lstatSync(path);
  if(s.isFile())
    processFile(path);
  if(s.isDirectory())
    processPath(path);
}

// recursively walk directories
function processPath(path) {
  var files=fs.readdirSync(path);
  for(var i in files)
    processFileOrDir(path+"/"+files[i]);
}

// process a file path
function processFile(path) {
  // skip none .html files
  if(!path.endsWith('.html'))
    return;

  // read file content
  var data=fs.readFileSync(path, 'utf8');
  // check all inline math delimiters
  for(var i in inlineMath)
    checkEqn(path, data, inlineMath[i][0], inlineMath[i][1], false);
  // check all display math delimiters
  for(var i in displayMath)
    checkEqn(path, data, displayMath[i][0], displayMath[i][1], true);
}

// check math given the delimiters
function checkEqn(filename, data, startTag, endTag, display) {
  var s;
  // loop over all delimiters
  while((s=data.indexOf(startTag))>=0) {
    data=data.substr(s+startTag.length);
    var e=data.indexOf(endTag);
    if(e<0) {
      console.log(filename+": Opening MathJax tag found but no MathJax end tag found.");
      process.exitCode=1;
      return;
    }
    // get the equation between the delimiters
    var eqnStr=data.substr(0, e);
    // predefined entities
    eqnStr=eqnStr.replace(/&quot;/g, '"');
    eqnStr=eqnStr.replace(/&amp;/g , '&');
    eqnStr=eqnStr.replace(/&apos;/g, "'");
    eqnStr=eqnStr.replace(/&lt;/g  , '<');
    eqnStr=eqnStr.replace(/&gt;/g  , '>');
    // numeric character reference
    // MISSING: replace &#nnn; with String.fromCodePoint(parseInt(nnn))
    // MISSING: replace &#xhhh; with String.fromCodePoint(parseInt("0x"+hex))

    // process the rest of the file content
    data=data.substr(e+endTag.length);

    // process the equation with MathJax and report TeX errors
    var output=adaptor.outerHTML(html.convert(macroDefinitions+eqnStr, {display: display}));
    var errors=output.match(/data-mjx-error="([^"]*)"/g);
    if(errors) {
      for(var i in errors) {
        process.exitCode=1;
        var error=errors[i].slice('data-mjx-error="'.length, -1);
        console.log(filename+": "+eqnStr+": "+error);
      }
    }
  }
}
