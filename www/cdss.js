// Connection banner and figure downloads (same conventions as the Modeling Agent workbench)
$(document).on('shiny:connected', function () {
  $('#connection-state').addClass('connected').removeClass('disconnected').text('Connected to local R');
});
$(document).on('shiny:disconnected', function () {
  $('#connection-state').removeClass('connected').addClass('disconnected').text('Disconnected from local R. Restart the app if this persists.');
});
// Downloads use the visible Plotly figure, including its current view.
window.cdssDownloadPlot = function (id, format) {
  var node = document.getElementById(id);
  if (node && !node.data) node = node.querySelector('.js-plotly-plot');
  if (!node || !node.data || !window.Plotly) return;
  Plotly.downloadImage(node, {format: format, filename: id, width: 1400, height: 800, scale: 2});
};
