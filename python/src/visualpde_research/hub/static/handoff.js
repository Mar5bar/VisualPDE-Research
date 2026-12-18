// Names shared by the import page and the hub's page, which hand models from VisualPDE over.
export const CHANNEL = "visualpde-research-import";
export const WAITING = "visualpde-research-waiting"; // a model kept until a hub tab takes it
export const MAX_AGE = 60 * 60 * 1000; // ms before a model nobody took is dropped
