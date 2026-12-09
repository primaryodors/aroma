
Every top agonist has to be docked so that any that fail to generate an active pose can be fixfailed. That is the first task in the process. Then once all top agonist docks are succeeding, I must dock every known agonist of every receptor in the active state. That is thousands of docks, and if any model is wrong, it can disrupt the whole process.

Once every agonist is succeeding, the next task is to copy the fixfailed and many-agonist receptor models into the validated folder, rerun dohm.py for all receptors, using validated models as templates, and reverify the success of every agonist dock. All the validated models have to be correct or the generated models will be unreliable.

Then once that's done, the next task will be to develop some kind of prediction algorithm. Every agonist, non-agonist, and inverse agonist will have to be docked, active and inactive states, in order to have the dataset on which to base a predictions algorithm. That's when I will bring the AI in for its mathematical and spatial expertise. I will at that point be relying on the AI to figure out the most effective way to predict which odorants are agonists of which receptors, ideally with some kind of intensity score. If predictions exceed 80% accuracy I will call that a win. But if any one receptor model is wrong, that 80% won't happen and the entire effort will be ruined.

Once a prediction method exists, I must dock all one thousand plus odorants in all four hundred plus receptors. That is almost a million docks since each pair gets an active dock and an inactive dock. That's potentially a couple terabytes of data. And if any receptor model is wrong, the whole process and all its results become suspect.

That's why this code MUST NEVER REGRESS.
